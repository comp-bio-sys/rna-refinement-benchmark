"""Combine cached RNAdvisor and OpenStructure records for the expanded series."""
from pathlib import Path
import collections,csv,gzip,hashlib,json,math,statistics
from rn5_config import BASE,ENTRIES,ROOT,F,O,W,SEED,GROUPS
KEYS=['primary_lddt','ost_fixed','ost_symmetry','ost_symmetry_rounded','rnadvisor_lddt','rnadvisor_bb','ost_bb',
      'primary_rmsd_A','rnadvisor_rmsd_A','barnaba_inf','mc_inf_all','cctbx_clashscore','raw_clashes','angle_pct','angle_mae']
LOWER={'primary_rmsd_A','rnadvisor_rmsd_A','cctbx_clashscore','raw_clashes','angle_pct','angle_mae'}
def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def write(file,data,fields=None):
    name=O/file;tmp=name.with_suffix('.tmp')
    with tmp.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields if fields is not None else list(data[0]))
        writer.writeheader();writer.writerows(data)
    tmp.replace(name)
def pack(file,data):
    path=O/file
    raw=''.join(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n' for x in data)
    path.write_bytes(gzip.compress(raw.encode(),mtime=0))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def condition(s):
    rule={'full':('Boltz-2','32-true','boltz_full_fp32'),
          'mixed':('Boltz-2','bf16-mixed','boltz_mixed_bf16'),
          'portable':('Chai-1','portable CPU','chai_portable')}
    assert s['group'] in GROUPS
    method,precision,label=rule[s['group']]
    assert method==s['method'] and precision==s['precision'] and int(s['seed'])==SEED
    return label
def states():
    data=read(W/'expanded_mc.csv')
    raw=[];mc={}
    for s in data:
        s['condition']=condition(s)
        for tag in ('helper','controls'):
            q=json.loads((W/'ost'/(s['pdb']+'.'+tag+'.json')).read_bytes())
            assert all(q[k]==s[k] for k in ('sha256','ref_sha256','pdb','refpdb'))
            if tag=='helper':h=q['values']
            else:c=q['values']
        assert h['status']=='SUCCESS' and h['ost_version']=='2.9.2' and h['chain_mapping']=={'A':'A'} and not h['inconsistent_residues']
        assert h['model']=='/in/'+s['pdb'] and h['reference']=='/in/'+s['refpdb']
        assert not h['lddt_no_stereochecks'] and h['lddt_inclusion_radius']==15 and round(c['bb'],3)==h['bb_lddt']
        s.update(ost_fixed=c['fixed'],ost_symmetry=c['symmetry'],ost_symmetry_rounded=round(c['symmetry'],3),
                 rnadvisor_lddt=h['lddt'],rnadvisor_bb=h['bb_lddt'],ost_bb=c['bb'],
                 abs_ost_fixed_difference=abs(c['fixed']-float(s['primary_lddt'])))
        assert s['abs_ost_fixed_difference']<1e-4
        for role in ['model','reference']:
            for key in ['clashes','bad_bonds','bad_angles']:
                s['ost_'+role+'_'+key]=len(h[role+'_'+key])
        raw.append(dict(pdb=s['pdb'],refpdb=s['refpdb'],sha256=s['sha256'],ref_sha256=s['ref_sha256'],helper=h,controls=c))
        for role in ['','ref']:
            file=s[role+'pdb'];p=W/'tmp'/(file+'.mcout')
            assert sha(p)==s['ref_mcout_sha256' if role else 'mcout_sha256']
            mc[file]=dict(pdb=file,stdout=p.read_text(),stderr=(W/'logs'/(file+'.log')).read_text())
    write('states.csv',data)
    pack('ost_records.jsonl.gz',raw);pack('mc_records.jsonl.gz',[mc[k] for k in sorted(mc)])
    print('Verified samples',len(data),'unique staged PDB names',len(mc))
    print('maximum fixed lDDT difference',max(float(s['abs_ost_fixed_difference']) for s in data))
    print('maximum RMSD difference, A',max(float(s['abs_rmsd_difference_A']) for s in data))
    return data
def pairs(data):
    items={(s['id'],s['stage']):s for s in data}
    paired={(s['id'],s['protocol']):s for s in read(F/'paired.csv')}
    pre_rows={i:r for (i,s),r in items.items() if s=='before'}
    fields=['id','target','method','group','precision','seed','condition']
    attempts=[]
    counts=collections.Counter()
    for r in read(F/'run_log.csv'):
        mid,stage=r['id'],r['stage']
        if mid not in pre_rows:continue
        assert stage in ('qrnas','openmm') and r['status'] in ('ok','failed')
        before=pre_rows[mid];post=items.get((mid,stage))
        observed=r['status']=='ok'
        assert observed==(post is not None)==((mid,stage) in paired)
        assert before['sha256']==r['input_sha256']
        assert (post['sha256'] if observed else '')==r.get('output_sha256','')
        info={k:before[k] for k in fields}
        info.update(protocol=stage,status=r['status'],error=r.get('error',''),seconds=r['seconds'],
                    input_sha256=r['input_sha256'],output_sha256=r.get('output_sha256',''),observed_pair=int(observed))
        attempts.append(info)
        counts[before['condition'],stage]+=1
    expected={(i,s) for i in pre_rows for s in ('qrnas','openmm')}
    assert len(attempts)==len(expected) and {(r['id'],r['protocol']) for r in attempts}==expected
    write('attempts.csv',attempts)
    availability=[]
    for label in sorted({p['condition'] for p in pre_rows.values()})+['all']:
        runs=[r for r in attempts if label=='all' or r['condition']==label]
        initial=len({r['id'] for r in runs})
        availability_row=dict(seed=SEED,condition=label,before=initial)
        for stage in ['qrnas','openmm']:
            batch=[r for r in runs if r['protocol']==stage]
            assert len(batch)==initial
            observed=sum(r['observed_pair'] for r in batch)
            availability_row[stage+'_attempted']=len(batch)
            availability_row[stage+'_observed']=observed
            availability_row[stage+'_missing']=len(batch)-observed
        availability.append(availability_row)
    write('availability.csv',availability)
    print('Primary state accounting',availability[-1])
    result=[]
    for (mid,stage),s in items.items():
        if stage=='before':continue
        pre=items[mid,'before'];src=paired[mid,stage]
        assert s['target']==pre['target']==src['target']
        row={k:s[k] for k in fields}
        row['protocol']=stage
        for k in KEYS:
            if k=='angle_pct':b,a=[float(src[q+'_angle']) for q in ('b','a')]
            elif k=='angle_mae':b,a=[float(src['angle_mae_'+q]) for q in ('before','after')]
            else:b,a=float(pre[k]),float(s[k])
            delta=round(a-b,3) if k in ['ost_symmetry_rounded','rnadvisor_lddt','rnadvisor_bb'] else a-b
            row['before_'+k]=b;row['after_'+k]=a;row['delta_'+k]=delta
        result.append(row)
    write('paired.csv',result,fields+['protocol']+[k+'_'+metric for metric in KEYS for k in ('before','after','delta')])
    groups=collections.defaultdict(list)
    for r in result:groups[r['condition'],r['protocol']].append(r)
    table=[]
    for label,stage in sorted(counts):
        g=groups[label,stage]
        for k in KEYS:
            b=[r['before_'+k] for r in g];a=[r['after_'+k] for r in g]
            delta=[r['delta_'+k] for r in g]
            assert all(math.isfinite(x) for x in delta)
            direction=-1 if k in LOWER else 1
            r=dict(condition=label,protocol=stage,metric=k,runs=len(g),targets=len(set(x['target'] for x in g)),
                   median_before=statistics.median(b) if b else None,median_after=statistics.median(a) if a else None,
                   median_change=statistics.median(delta) if delta else None,
                   improved=sum(direction*x>0 for x in delta),tied=sum(x==0 for x in delta),worse=sum(direction*x<0 for x in delta),
                   attempted=counts[label,stage],missing=counts[label,stage]-len(g))
            if stage=='qrnas' and k in ('primary_lddt','rnadvisor_lddt','mc_inf_all'):
                print(label,k,'gains/ties/losses',r['improved'],r['tied'],r['worse'],'median change',r['median_change'])
            table.append(r)
    write('summary.csv',table)
    groups=collections.defaultdict(dict)
    for r in result:
        if r['condition'] in ('boltz_mixed_bf16','boltz_full_fp32'):
            key=(r['protocol'],r['target'],r['seed'])
            assert r['condition'] not in groups[key]
            groups[key][r['condition']]=r
    diff=[]
    for (protocol,target,seed),g in sorted(groups.items()):
        if len(g)!=2:continue
        m=g['boltz_mixed_bf16'];f=g['boltz_full_fp32']
        row=dict(protocol=protocol,target=target,seed=seed,mixed_id=m['id'],full_id=f['id'])
        for k in KEYS:
            row['mixed_delta_'+k]=m['delta_'+k]
            row['full_delta_'+k]=f['delta_'+k]
            row['mixed_minus_full_delta_'+k]=m['delta_'+k]-f['delta_'+k]
        diff.append(row)
    if SEED==1:
        columns=['protocol','target','seed','mixed_id','full_id']
        columns+=[k+'_delta_'+metric for metric in KEYS for k in ('mixed','full','mixed_minus_full')]
        write('precision_pairs.csv',diff,columns)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    pairs(states())

