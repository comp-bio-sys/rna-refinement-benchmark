#!/usr/bin/env python3
"""Offline, table-only comparison of fixed refinement choices. Requires Python 3.10+ and NumPy."""
import argparse, csv, hashlib, io, json, math, os, re
from collections import defaultdict, Counter
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/policy5'
DRAWS=50000
SEED=504271
PROTOCOLS=('qrnas','qrnas_std','openmm','obc2')
ALIAS={'vacuum':'openmm','standard':'qrnas_std'}
PRIMARY5={'8HZE','9HRF','9EBV','12CI'}
CONDITIONAL5={'9M6B'}
INPUTS={}
OUTPUTS=defaultdict(list)

def require(condition,msg):
    if not condition: raise ValueError(msg)

def load(path):
    path=(ROOT/path).resolve()
    rel=path.relative_to(ROOT).as_posix()
    require(path.suffix=='.csv' and not path.is_relative_to(OUT),'Expected a study input CSV')
    buf=path.read_bytes()
    INPUTS[rel]=hashlib.sha256(buf).hexdigest()
    return list(csv.DictReader(io.StringIO(buf.decode('utf-8-sig'))))

def index(rows,key):
    result={key(r):r for r in rows}
    require(len(result)==len(rows),'Nonunique input key')
    return result

def finite(x):
    v=float(x)
    require(math.isfinite(v),'Missing or non-finite value on a scored pair')
    return v

def close(x,y):
    return abs(finite(x)-finite(y))<1e-12

def action_rows(scope,predictor,rows):
    for r in rows:
        rec=dict(scope=scope,predictor=predictor,**r)
        for method in ('modern','historical'):
            if method in r:
                rec['use_refined_'+method]=int(r[method]<0)
            else:
                rec[method]=rec['use_refined_'+method]=''
        if 'd_rmsd' not in r:rec['d_rmsd']=''
        OUTPUTS['actions'].append(rec)

def challenge(hist):
    panel=load('results/expanded/four_settings.csv')
    meta=index([r for r in load('results/curation/model_attribution.csv') if r['panel']=='True'],lambda r:r['id'])
    floor=index(load('results/qrstd3/50/paired.csv'),lambda r:r['id'])
    dep=index([r for r in load('results/review4/mapped_scores.csv') if r['scenario']=='deposited'],lambda r:(r['id'],ALIAS.get(r['protocol'],r['protocol'])))
    require(len(panel)==600 and len(meta)==len(floor)==150 and len(dep)==536,'Unexpected challenge counts')
    data=defaultdict(list)
    for r in panel:
        i=r['id'];p=ALIAS.get(r['protocol'],r['protocol']);m=meta[i];h=hist[i,p]
        require(h['panel']=='challenge' and m['target']==h['target']==r['target'] and m['block']==h['block']==r['block'],'Challenge linkage')
        require(close(h['modern'],r['d_clashscore']) and close(h['d_lddt'],r['d_lddt']),'Challenge value mismatch')
        rec=dict(id=i,target=m['target'],block=m['block'],source=m['source_cluster'],pool=m['pool'],seed=0,
                 protocol=p,modern=finite(r['d_clashscore']),historical=finite(h['historical']),
                 d_lddt=finite(r['d_lddt']),d_rmsd=finite(r['d_rmsd']))
        data['challenge'].append(rec)
        if finite(floor[i]['b_clashscore'])>0:data['challenge_positive'].append(rec)
        else:require(rec['modern']>=0,'Gain from a zero clashscore')
        if (i,p) in dep:
            a=dep[i,p]
            require(a['target']==r['target'] and a['block']==r['block'],'Mapped outcome mismatch')
            data['challenge_deposited'].append(dict(rec,d_lddt=finite(a['lddt']),d_rmsd=finite(a['rmsd'])))
        else:require(m['target'] in ['R1271','R1293'],'Unexplained missing mapped reference')
    for key,n in [('challenge',150),('challenge_positive',137),('challenge_deposited',134)]:
        rows=data[key]
        require(Counter(r['protocol'] for r in rows)==Counter({p:n for p in PROTOCOLS}),'Incomplete setting')
        if key=='challenge':
            require(len({r['target'] for r in rows})==19 and len({r['block'] for r in rows})==16 and len({r['source'] for r in rows})==19,'Clustering mismatch')
        run_scope(key,'archived',rows,cross=True)

def fresh(name,attempts,hist=None,eligible=None):
    """Use complete seed pairs within each group and protocol. Never treat a failed refinement as a score."""
    groups=defaultdict(list)
    for r in attempts:
        if eligible is not None and r['reference_id'] not in eligible: continue
        p=ALIAS.get(r['protocol'],r['protocol'])
        require(p in PROTOCOLS and r['group'] and r['reference_id'] and r['id'],'Missing cohort identifiers')
        require(r['status'] in {'ok','failed','excluded'} and r['seed'] in ('1','2'),'Need explicit success/failure status for seeds 1 and 2')
        groups[r['group'],p,r['reference_id']].append(r)
    bygroup=defaultdict(list)
    require(groups,'Empty cohort')
    seen=set()
    for (group,p,t),pair in sorted(groups.items()):
        require(len(pair)==2 and {r['seed'] for r in pair}=={'1','2'},f'Missing or duplicate seed attempts on {group}/{p}/{t}')
        complete=all(r['status']=='ok' for r in pair)
        for r in sorted(pair,key=lambda a:a['seed']):
            key=r['id'],p
            require(key not in seen,'Duplicate attempt'); seen.add(key)
            OUTPUTS['attempts'].append(dict(scope=name,predictor=group,protocol=p,target=t,id=r['id'],seed=r['seed'],
                cohort=r.get('origin_cohort',name),status=r['status'],included=int(complete),reason='complete pair' if complete else
                (r['status'] if r['status']!='ok' else 'other seed unavailable')))
            if r['status']!='ok':
                require(hist is None or key not in hist,'Failure has a paired output')
                continue
            rec=dict(id=r['id'],target=t,block=t,source=group,pool=r.get('origin_cohort',name),seed=int(r['seed']),protocol=p,
                     modern=finite(r['d_clashscore']),d_lddt=finite(r['d_lddt']))
            if r.get('d_rmsd','')!='':rec['d_rmsd']=finite(r['d_rmsd'])
            if hist is not None:
                h=hist[key]
                require(h['target']==t and h['group']==group and h['seed']==r['seed'] and
                        close(h['d_lddt'],r['d_lddt']) and close(h['modern'],r['d_clashscore']),'Seed linkage mismatch')
                rec['historical']=finite(h['historical'])
            if complete:bygroup[group,p].append(rec)
    for group,p in sorted({k[:2] for k in groups}):
        rows=bygroup[group,p]
        if hist is not None:
            expected=10 if name=='principal10' else 5
            n=sum(k[0]==group and k[1]==p for k in groups)
            require(n==expected and len(rows)==2*(expected-int(expected==10 and group=='portable' and p in ('openmm','obc2'))),'Seed pair counts')
        if rows:run_scope(name,group,rows,cross=False)

def read_extension(prefixes=('run5s1','run5s2'),test=False):
    """Read both final seed registers and all four comparisons. Rejected screenings stay explicit."""
    attempts=[];targets=None
    for seed,folder in enumerate(prefixes,1):
        root='results/'+folder+'/'
        screen=load(root+'screening.csv')
        if test:screen=[r for r in screen if r['group']!='mixed']  # exercise against the earlier table schema
        meta=index(screen,lambda r:r['id'])
        codes={r['reference_id'] for r in screen}
        require(codes and (targets is None or codes==targets),'Seed target sets differ')
        targets=codes
        require(Counter((r['reference_id'],r['group']) for r in screen)==Counter((k,v) for k in codes for v in ['full','portable']),'Incomplete predictions')
        for r in screen:
            require(r['seed']==str(seed) and r['status'] in ('eligible','excluded'),'Extension still incomplete')
        logs=[];outcomes=[]
        for prefix in ('','controls_'):
            logs+=load(root+prefix+'run_log.csv')
            outcomes+=load(root+prefix+'paired.csv')
        if test:
            logs=[r for r in logs if r['id'] in meta]
            outcomes=[r for r in outcomes if r['id'] in meta]
        logs=index(logs,lambda r:(r['id'],r['stage']))
        outcomes=index(outcomes,lambda r:(r['id'],r['protocol']))
        require(set(logs)=={(r['id'],p) for r in screen if r['status']=='eligible' for p in PROTOCOLS},'Incomplete extension attempt register')
        require(set(outcomes)=={k for k,r in logs.items() if r['status']=='ok'},'Extension score/attempt mismatch')
        for mid,r in sorted(meta.items()):
            for p in PROTOCOLS:
                a={k:r[k] for k in ['id','reference_id','group','seed']}
                a.update(protocol=p,status='excluded')
                if r['status']=='eligible':
                    a['status']=logs[mid,p]['status']
                    require(a['status'] in ('ok','failed'),'Unresolved extension job')
                if a['status']=='ok':
                    y=outcomes[mid,p]
                    require(all(y[k]==a[k] for k in ('reference_id','group','seed')),'Extension metadata mismatch')
                    a.update({k:y[k] for k in ('d_clashscore','d_lddt','d_rmsd')})
                attempts.append(a)
    return attempts

def compare_extension(added,base,keep):
    require(not {r['reference_id'] for r in added}&{r['reference_id'] for r in base},'New cohort overlaps an original target')
    prior=[dict(r,origin_cohort='family5') for r in base if r['reference_id'] in keep]
    require({r['reference_id'] for r in added}==PRIMARY5|CONDITIONAL5,'Expected locked primary and conditional accessions')
    for scope,codes in [('primary5',PRIMARY5),('extension5',PRIMARY5|CONDITIONAL5)]:
        new=[dict(r,origin_cohort=scope) for r in added if r['reference_id'] in codes]
        require(len(prior)==80 and len(new)==16*len(codes),'Incomplete paired cohort')
        fresh(scope,new)
        fresh(scope+'_plus_family5',new+prior)

def setup(extra,extension):
    hist=index(load('results/localclash4/paired_definitions.csv'),lambda r:(r['id'],r['protocol']))
    require(len(hist)==787,'Expected 787 historical score comparisons')
    challenge(hist)
    original=load('results/expanded/attempts.csv')
    base=[r for r in original if r['group'] in ('full','portable')]
    keep={r['code'] for r in load('results/exposure4/exclusions.csv') if r['subset']=='family' and r['retained']=='True'}
    require(len(original)==190 and len(base)==160 and keep=={'8ZNQ','23JZ','9HRO','8ITS','9XAL'},'Unexpected principal panel')
    fresh('principal10',base,hist)
    fresh('family5',base,hist,keep)
    if extension:
        compare_extension(read_extension(),base,keep)
    for spec in extra:
        name,sep,source=spec.partition('=')
        require(sep and re.fullmatch('[a-zA-Z0-9_]+',name) and name not in {r['scope'] for r in OUTPUTS['attempts']},'Choose a distinct cohort label')
        fresh('additional_'+name,load(source))

def array_index(labels):
    values,codes=np.unique(labels,return_inverse=True)
    return list(values),codes.astype(int)

def bootstrap(t,b,s,D,C,cross,positive=False):
    """Each target keeps equal weight per draw of its block. Re-normalize source multiplicities within target."""
    nt=int(t.max())+1;nb=int(b.max())+1;ns=int(s.max())+1
    cells=[np.flatnonzero(t==j) for j in range(nt)]
    block=[b[i[0]] for i in cells]
    require(all((b[i]==block[j]).all() for j,i in enumerate(cells)),'Target split across blocks')
    # Columns cover several paired outcomes, never independently resampled.
    m=D.shape[1];dc=D*C
    M=np.column_stack([D,dc,C])
    grouped=np.array([M[i].mean(0) for i in cells])
    target_values=effects(grouped,m)
    point=target_values.mean(0)
    # This diagnostic comparator accepts exactly as many models as the gate in each target, in expectation.
    rng=np.random.default_rng(SEED)
    values=[];drop=0;empty=0;attempt=0
    while sum(len(a) for a in values)<DRAWS:
        size=min(1000,DRAWS-sum(len(a) for a in values))
        wb=rng.exponential(size=(size,nb)) if positive else rng.multinomial(nb,np.full(nb,1/nb),size=size)
        attempt+=size
        if cross:
            ws=rng.exponential(size=(size,ns)) if positive else rng.multinomial(ns,np.full(ns,1/ns),size=size)
            numerator=np.zeros((size,3*m))
            denom=np.zeros(size)
            missing=np.zeros(size,bool)
            for cell,k in zip(cells,block):
                v=ws[:,s[cell]]
                mass=v.sum(1)
                msk=mass>0
                missing |= (~msk)&(wb[:,k]>0)
                weighted=(v@M[cell])/np.where(msk,mass,1)[:,None]
                mult=msk*wb[:,k]
                numerator+=mult[:,None]*effects(weighted,m)
                denom+=mult
            ok=denom>0;empty+=int((~ok).sum());drop+=int(missing.sum())
            values.append(numerator[ok]/denom[ok,None])
        else:
            W=wb[:,block]
            values.append((W@target_values)/W.sum(1)[:,None])
        require(attempt<=DRAWS*2,'Too many unsupported draws')
    q=np.quantile(np.vstack(values),[.025,.975],axis=0)
    return point.reshape(3,m),target_values.reshape(nt,3,m),q.reshape(2,3,m),drop,empty

def effects(M,m):
    r,a,c=np.split(M,[m,2*m],axis=1)
    return np.column_stack((a,a-r,a-c*r))

def leave_out(c,y,t,mask):
    ii=t[mask]
    N=np.bincount(ii)
    def means(x):return np.bincount(ii,weights=x[mask])[N>0]/N[N>0]
    A=means(c*y);R=means(y);G=means(c)
    return dict(models=int(mask.sum()),targets=int((N>0).sum()),selected=int(c[mask].sum()),refine_mean=R.mean(),
                vs_keep=A.mean(),vs_refine=(A-R).mean(),vs_random=(A-G*R).mean())

def run_scope(scope,predictor,rows,cross):
    action_rows(scope,predictor,rows)
    protocols=sorted({r['protocol'] for r in rows})
    groups={p:sorted([r for r in rows if r['protocol']==p],key=lambda r:r['id']) for p in protocols}
    ref=groups[protocols[0]]
    keys=['id','target','block','source','seed','pool']
    for group in groups.values():
        require(len({r['id'] for r in group})==len(ref)==len(group) and all(all(x[k]==z[k] for k in keys) for x,z in zip(ref,group)),'Unpaired comparison')
    targets,t=array_index([r['target'] for r in ref]);blocks,b=array_index([r['block'] for r in ref])
    sources,s=array_index([r['source'] for r in ref]);pools,u=array_index([r['pool'] for r in ref])
    combos=[];d=[];c=[]
    for p,group in groups.items():
        fields=[('lddt','d_lddt',1.,0.),('lddt_001','d_lddt',1.,.001),('lddt_005','d_lddt',1.,.005)]
        if all('d_rmsd' in x for x in group):fields.append(('neg_rmsd','d_rmsd',-1.,0.))
        for method in ('modern','historical'):
            if method=='historical' and (scope=='challenge_positive' or 'historical' not in group[0]):continue
            g=np.array([x[method] for x in group])
            for label,field,sign,cut in fields:
                y=sign*np.array([r[field] for r in group])
                y[np.abs(y)<=cut]=0
                combos.append((p,method,label,int((g==0).sum())))
                d.append(y);c.append((g<0).astype(float))
    D,C=np.column_stack(d),np.column_stack(c)
    point,T,Q,drop,empty=bootstrap(t,b,s,D,C,cross)
    alternative={}
    if scope=='challenge':
        for alt,axes,positive in [('block_only',False,False),('crossed_exponential',True,True)]:
            check,_,sensitivity,unsupported,failed=bootstrap(t,b,s,D,C,axes,positive)
            require(np.max(np.abs(check-point))<1e-14 and unsupported==failed==0,'Uncertainty sensitivity failed')
            alternative[alt]=sensitivity
    allmask=np.ones(len(t),bool)
    for j,(p,method,label,ties) in enumerate(combos):
        y=D[:,j];g=C[:,j];a=g*y;r=(g-1)*y
        key=dict(scope=scope,predictor=predictor,protocol=p,scorer=method,utility=label)
        n=len(y);nt=len(targets)
        chosen=g==1
        check=leave_out(g,y,t,allmask)
        summary=dict(key,models=n,targets=nt,blocks=len(blocks),sources=len(sources),selected=int(g.sum()),clash_ties=ties,
            accepted_wins=int((a>0).sum()),accepted_losses=int((a<0).sum()),accepted_neutral=int((chosen&(y==0)).sum()),
            missed_wins=int((r<0).sum()),averted_losses=int((r>0).sum()),
            target_gains_vs_keep=int((T[:,0,j]>0).sum()),target_losses_vs_keep=int((T[:,0,j]<0).sum()),
            target_gains_vs_refine=int((T[:,1,j]>0).sum()),target_losses_vs_refine=int((T[:,1,j]<0).sum()),
            refine_mean=check['refine_mean'],model_vs_keep=a.mean(),model_vs_refine=r.mean(),
            model_refine_mean=y.mean(),bootstrap='crossed' if cross else 'whole_target',draws=DRAWS,
            draws_dropping_target=drop,redrawn_empty=empty)
        for k,name in enumerate(('vs_keep','vs_refine','vs_random')):
            require(abs(point[k,j]-check[name])<1e-12,'Point estimate mismatch')
            summary[name]=point[k,j];summary[name+'_lo']=Q[0,k,j];summary[name+'_hi']=Q[1,k,j]
        require(abs(summary['vs_keep']-summary['vs_refine']-summary['refine_mean'])<1e-12,'Policy identity')
        summary['targets_with_choice_variation']=0
        for z,target in enumerate(targets):
            ix=np.flatnonzero(t==z)
            hits=int(g[ix].sum());summary['targets_with_choice_variation']+=int(0<hits<len(ix))
            OUTPUTS['target_means'].append(dict(key,target=target,block=blocks[b[ix[0]]],models=len(ix),selected=hits,
                refine_mean=y[ix].mean(),vs_keep=T[z,0,j],vs_refine=T[z,1,j],vs_random=T[z,2,j]))
        OUTPUTS['summary'].append(summary)
        for alt,bounds in alternative.items():
            for k,contrast in enumerate(('vs_keep','vs_refine','vs_random')):
                OUTPUTS['uncertainty_sensitivity'].append(dict(key,scheme=alt,draws=DRAWS,contrast=contrast,
                    estimate=point[k,j],lo=bounds[0,k,j],hi=bounds[1,k,j]))
        if label!='lddt':continue
        for kind,names,idx in [('block',blocks,b),('source',sources,s),('archive',pools,u)]:
            if len(names)<2:continue
            for z,name in enumerate(names):
                OUTPUTS['omissions'].append(dict(key,omitted_kind=kind,omitted=name,**leave_out(g,y,t,idx!=z)))

def fmt(value):
    if isinstance(value,(float,np.floating)):return '0' if abs(value)<1e-15 else format(value,'.12g')
    return str(value)

def compact():
    """Only per-model decisions on current clashscores and original (unthresholded) lDDT."""
    register=defaultdict(list)
    for r in OUTPUTS['attempts']:register[r['scope'],r['predictor'],r['protocol']].append(r)
    keys='scope predictor protocol targets models selected accepted_wins accepted_losses target_gains_vs_keep target_losses_vs_keep refine_mean vs_keep vs_keep_lo vs_keep_hi vs_refine vs_refine_lo vs_refine_hi vs_random vs_random_lo vs_random_hi'.split()
    bykey={(r['scope'],r['predictor'],r['protocol']):r for r in OUTPUTS['summary'] if r['utility']=='lddt' and r['scorer']=='modern'}
    for idx in sorted(set(bykey)|set(register)):
        g=register.get(idx,[])
        sx=bykey.get(idx)
        out={key:sx[key] if sx is not None else '' for key in keys}
        if sx is None:out.update(scope=idx[0],predictor=idx[1],protocol=idx[2],targets=0,models=0)
        if g:
            require(sum(r['included'] for r in g)==out['models'],'Complete-pair mismatch')
            cnt=Counter(r['status'] for r in g)
            out.update(planned=len(g),attempted=len(g)-cnt['excluded'],failed=cnt['failed'],excluded=cnt['excluded'],
                       success_without_pair=cnt['ok']-out['models'])
            if idx[0] in ('primary5_plus_family5','extension5_plus_family5'):
                new=idx[0].removesuffix('_plus_family5')
                for omitted,remaining in [('family5',new),(new,'family5')]:
                    matched=[r for r in OUTPUTS['omissions'] if r['scope']==idx[0] and r['predictor']==idx[1] and r['protocol']==idx[2] and
                             r['scorer']=='modern' and r['omitted_kind']=='archive' and r['omitted']==omitted]
                    if matched:
                        require(len(matched)==1 and all(abs(matched[0][q]-bykey[remaining,idx[1],idx[2]][q])<1e-12 for q in
                                ('models','targets','selected','vs_keep','vs_refine','vs_random')),'Pooled deletion disagrees with cohort')
        else:out.update(planned=out['models'],attempted=out['models'],failed=0,excluded=0,success_without_pair=0)
        OUTPUTS['paper_table'].append(out)

def render(files):
    for label,rows in OUTPUTS.items():
        buf=io.StringIO();writer=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader()
        for row in rows:
            require(set(row)==set(rows[0]),'Schema mismatch: '+label)
            writer.writerow({k:fmt(v) for k,v in row.items()})
        files[label+'.csv']=buf.getvalue().encode()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true',help='Recompute tables in memory and compare archived bytes without writing')
    parser.add_argument('--append',action='append',default=[],metavar='NAME=relative/attempts.csv',help='Add a complete register of paired seed attempts for a separate, fixed predictor cohort')
    parser.add_argument('--with-extension',action='store_true',help='Also require and score final run5s1 and run5s2 tables')
    args=parser.parse_args()
    if args.verify and not (args.append or args.with_extension):
        old=json.loads((OUT/'manifest.json').read_text())
        args.append=old['append'];args.with_extension=old['with_extension']
    require(len({s.split('=')[0] for s in args.append})==len(args.append),'Duplicate additional cohort')
    setup(args.append,args.with_extension)
    compact()
    files={};render(files)
    manifest=dict(seed=SEED,draws=DRAWS,numpy=np.__version__,inputs=INPUTS,append=args.append,with_extension=args.with_extension,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        outputs={name:hashlib.sha256(buf).hexdigest() for name,buf in files.items()})
    if args.verify:
        old=json.loads((OUT/'manifest.json').read_text())
        if old.get('numpy')!=np.__version__:print('Different NumPy version, verifying deterministic values')
        manifest['numpy']=old['numpy']
    files['manifest.json']=(json.dumps(manifest,sort_keys=True,indent=2)+'\n').encode()
    if not args.verify:OUT.mkdir(parents=True,exist_ok=True)
    for name,value in files.items():
        if args.verify:require((OUT/name).read_bytes()==value,'Verification failed: '+name)
        else:(OUT/name).write_bytes(value)
    print('Verified' if args.verify else 'Wrote',len(files),'policy files.',{k:len(v) for k,v in OUTPUTS.items()})

if __name__=='__main__':main()
