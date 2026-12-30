#!/usr/bin/env python3
"""Exploratory continuous geometry comparison on masks shared with the experimental chain."""
import argparse, csv
import numpy as np
from validation_pairs import ROOT, OUT, read, get, flags

def xyz(path):
    atoms=[]
    for l in path.read_text().splitlines():
        if l.startswith('ATOM  '):
            k=(l[21].strip(),int(l[22:26]),l[17:20].strip(),l[12:16].strip())
            atoms.append((k,[float(l[s:s+8]) for s in (30,38,46)]))
    k,loc=zip(*sorted(atoms))
    return k,np.array(loc)

def geometry(x,inds):
    if inds.shape[1]==2:return np.linalg.norm(x[inds[:,0]]-x[inds[:,1]],axis=1)
    p,q,r=x[inds.T]
    a=p-q; b=r-q
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b),axis=1),(a*b).sum(1)))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extra', action='store_true',help='Also include the exploratory electrostatics and step-size runs')
    parser.add_argument('--revision',action='store_true')
    args=parser.parse_args()
    lookup={}
    for file in ('cohort.csv','modern_cohort.csv'):
        with (ROOT/'data'/file).open() as f:
            for r in csv.DictReader(f):lookup[r['id']]=r['target']
    refs=read('references')
    rows=[]
    labels=['qrnas','openmm','qrnas100','openmm_seed','modern_qrnas']
    if args.extra: labels.extend(['qrnas_default','qrnas_elec','qrnas_long'])
    folder=OUT
    if args.revision:
        folder=ROOT/'results/revision'
        folder.mkdir(exist_ok=True)
        labels=['openmm_extension','openmm_repeat','openmm_retry','openmm_obc','qrnas_std500','qrnas_standard_off']
        if (OUT/'openmm_obc_check_matched.csv').is_file(): labels.append('openmm_obc_check')
    for label in labels:
        pre='modern_before' if label.startswith('modern_') else 'before'
        directory='qrnas_modern' if label.startswith('modern_') else label
        baseline=read(pre)
        for mid,r in read(label).items():
            target=lookup[mid]
            a,b,c=get(pre,baseline[mid]),get(label,r),get('references',refs[target])
            assert a['common']['atom_map_sha256']==b['common']['atom_map_sha256']==c['common']['atom_map_sha256']
            ka,x=xyz(ROOT/'data/models'/(mid+'.pdb'))
            kb,y=xyz(ROOT/'results'/directory/(mid+'.pdb'))
            kc,z=xyz(ROOT/'data/references'/(target+'.pdb'))
            assert ka==kb==kc
            out=dict(protocol=label,id=mid,target=target)
            for name,size in [('bond',2),('angle',3)]:
                fa,fb,fc=[flags(d,name) for d in (a,b,c)]
                shared=np.array(sorted(fa.keys()&fb.keys()&fc.keys()),dtype=np.int64)
                idx=np.column_stack([(shared>>s)&65535 for s in reversed(range(0,16*size,16))])-1
                assert idx.min()>=0 and idx.max()<len(ka)
                u,v,w=[geometry(t,idx) for t in (x,y,z)]
                out[name+'_n']=len(shared)
                for t,s in [('before',u),('after',v)]:
                    out[name+'_mae_'+t]=float(np.abs(s-w).mean())
                out[name+'_mae_change']=out[name+'_mae_after']-out[name+'_mae_before']
                # This threshold check uses the same denominators and geometry restraints, with stricter classification.
                for t,d,f in [('before',a,fa),('after',b,fb)]:
                    index={(k[0],k[1],k[3]):ii for ii,k in enumerate(ka,1)}
                    six=set()
                    for kind,values,keys in d['events']:
                        if kind!=name or abs(values[0])<6:continue
                        key=[index[(ch,pos,atom)] for ch,pos,atom in keys]
                        if key[0]>key[-1]:key.reverse()
                        code=0
                        for q in key:code=(code<<16)+q
                        assert f[code]==1
                        six.add(code)
                    out[name+'_6sd_out_'+t]=len(six.intersection(shared))
            rows.append(out)
    with (folder/'continuous_geometry.tmp').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    (folder/'continuous_geometry.tmp').replace(folder/'continuous_geometry.csv')
if __name__=='__main__':main()
