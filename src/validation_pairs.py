#!/usr/bin/env python3
"""Compare geometry using the intersection of exact RNA restraints evaluated in each pair."""
import argparse, csv, json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/validation'
CACHE=ROOT/'work/validation'

def flags(record,name):
    if name in ['bond','angle']:
        return {abs(v):int(v<0) for v in record['common'][name]}
    if name in ['suite','pucker']:
        return {(r['chain'],r['resseq']):r[name+'_out'] for r in record['residues'] if r[name+'_out'] is not None}
    raise ValueError(name)

def read(label):
    with (OUT/(label+'.csv')).open() as f:
        return {r['id']:r for r in csv.DictReader(f)}

def get(label,r):
    rec=json.loads((CACHE/label/(r['id']+'.json')).read_text())
    assert r['sha256']==rec['sha256']
    return rec

def compare(before,after):
    a=before['model']; b=after['model']
    assert a['id']==b['id']
    assert a['n_heavy']==b['n_heavy'] and a['n_residues']==b['n_residues']
    assert before['common']['atom_map_sha256']==after['common']['atom_map_sha256']
    row={'id':a['id'],'n_heavy':a['n_heavy'],'n_residues':a['n_residues'],
         'n_hydrogen_change':b['n_hydrogen']-a['n_hydrogen'],
         'clash_count_change':b['n_clashes']-a['n_clashes'],
         'clashscore_change':b['clashscore']-a['clashscore'],
         'clashscore_05_change':b['clashscore_05']-a['clashscore_05']}
    for name in ['bond','angle','suite','pucker']:
        x=flags(before,name); y=flags(after,name)
        for q,o in [(x,a),(y,b)]:
            assert len(q)==o[name+'_n'] and sum(q.values())==o[name+'_out']
        overlap=x.keys()&y.keys()
        total=len(overlap)
        start=sum(x[k] for k in overlap)
        end=sum(y[k] for k in overlap)
        fixed=sum(x[k]>y[k] for k in overlap)
        introduced=sum(x[k]<y[k] for k in overlap)
        assert start-end==fixed-introduced
        info=dict(n=total,before_only=len(x)-total,after_only=len(y)-total,
                  out_before=start,out_after=end,fixed=fixed,introduced=introduced,
                  pct_before=100*start/total if total else None,
                  pct_after=100*end/total if total else None,
                  delta_pp=100*(end-start)/total if total else None)
        row.update({name+'_'+k:v for k,v in info.items()})
    return row

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('protocols',nargs='+')
    args=parser.parse_args()
    for protocol in args.protocols:
        start='modern_before' if protocol.startswith('modern_') else 'before'
        baseline=read(start)
        post=read(protocol)
        if not post: raise ValueError('empty pair set')
        rows=[compare(get(start,baseline[mid]),get(protocol,r)) for mid,r in post.items()]
        with (OUT/(protocol+'_matched.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
        print(protocol,len(rows),'identical heavy-atom sets')
        for k in ['bond','angle','suite','pucker']:
            print(k,'unequal masks',sum(bool(r[k+'_after_only'] or r[k+'_before_only']) for r in rows),
                  'before-only',sum(r[k+'_before_only'] for r in rows),'after-only',sum(r[k+'_after_only'] for r in rows),
                  'shared',sum(r[k+'_n'] for r in rows),'corrected',sum(r[k+'_fixed'] for r in rows),
                  'new',sum(r[k+'_introduced'] for r in rows))
if __name__=='__main__': main()
