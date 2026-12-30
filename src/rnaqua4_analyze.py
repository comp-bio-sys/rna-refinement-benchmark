#!/usr/bin/env python3
"""Derive all comparison tables from frozen local contact records, without binaries."""
from collections import defaultdict
import csv
import gzip
import io
import json
import math
from statistics import median, fmean
import rnaqua4_batch as b

ROOT, OUT = b.ROOT, b.OUT
VALID = ROOT/'results/validation'
STAGES = ['before','qrnas','openmm']


def records(path):
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else path.open()) as f:
        return [json.loads(line) for line in f]


def csvtext(rows):
    stream = io.StringIO(newline='')
    wr = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
    wr.writeheader()
    wr.writerows(rows)
    return stream.getvalue()


def group(rows, key):
    groups = defaultdict(list)
    for r in rows:
        groups[r[key]].append(r)
    yield from sorted(groups.items())


def rank(values):
    out = [None]*len(values)
    positions = defaultdict(list)
    for i, val in enumerate(values):
        positions[val].append(i)
    lo = 1
    for v in sorted(positions):
        nextpos = lo + len(positions[v])
        for i in positions[v]:
            out[i] = (lo + nextpos - 1)/2
        lo = nextpos
    return out


def spearman(x, y):
    if min(len(set(x)),len(set(y))) < 2:
        return ''
    a, b = rank(x),rank(y)
    center = (len(x)+1)/2
    return sum((u-center)*(v-center) for u,v in zip(a,b))/math.sqrt(
        sum((u-center)**2 for u in a)*sum((v-center)**2 for v in b))


def sign(x):
    return int(x>0) - int(x<0)


def atom(s):
    assert len(s)==16 and s[6]==' ' and s[-1]==' ', s
    return (s[:2].strip(),int(s[2:6]),s[11:15].strip())


def primary_tables():
    ids = (ROOT/'data/panel.txt').read_text().split()
    raw = records(OUT/'primary.jsonl.gz')
    cohort = b.index(ROOT/'data/cohort.csv')
    lookup = {(r['id'],r['stage']):r for r in raw}
    assert len(lookup)==len(raw)==450
    settings = {(r['id'],r['protocol']):r for r in b.rows(ROOT/'results/expanded/four_settings.csv')}
    states, pairs, summaries = [], [], []
    base = {}
    for stage in STAGES:
        current = b.index(VALID/(stage+'.csv'))
        events = {r['id']:r['events'] for r in records(VALID/(stage+'_events.jsonl.gz'))}
        for mid in ids:
            r, m = lookup[mid,stage],current[mid]
            assert r['status']=='ok' and r['input_sha256']==m['sha256']
            assert r['n_heavy']==int(m['n_heavy'])
            tags = {k:r[k] for k in ('id','pool','target','block')}
            assert all(cohort[mid][k]==v for k,v in tags.items())
            old = {tuple(sorted((atom(a),atom(z)))) for a,z,g in r['contacts']}
            new = {tuple(sorted(tuple(x) for x in atoms)) for t,v,atoms in events[mid] if t=='clash'}
            assert len(new)==int(m['n_clashes']) and len(old)==r['n_clashes']
            a, z = r['unrounded'], float(m['clashscore'])
            assert math.isclose(z,1000*len(new)/int(m['n_atoms']),abs_tol=1e-12)
            states.append(dict(**tags,stage=stage,input_sha256=m['sha256'],n_heavy=r['n_heavy'],
                historical_atoms=r['n_atoms'],current_atoms=int(m['n_atoms']),
                historical_clashes=len(old),current_clashes=len(new),shared_pairs=len(old&new),
                historical_only=len(old-new),current_only=len(new-old),
                pair_jaccard=len(old&new)/len(old|new) if old|new else '',
                historical=a,historical_display=r['score'],current=z,historical_minus_current=a-z))
            if stage=='before':
                base[mid]=(a,z)
                continue
            protocol = 'vacuum' if stage=='openmm' else stage
            check = settings[mid,protocol]
            d1,d2 = a-base[mid][0],z-base[mid][1]
            assert math.isclose(d2,float(check['d_clashscore']),abs_tol=1e-12)
            ddisp = round(r['score']-round(base[mid][0],2),2)
            dlddt = float(check['d_lddt'])
            pairs.append(dict(**tags,protocol=protocol,historical_delta=d1,current_delta=d2,
                 historical_display_delta=ddisp,d_lddt=dlddt,historical_sign=sign(d1),
                 current_sign=sign(d2),strict_reversal=int(d1*d2<0),
                 tie_disagreement=int((d1==0)!=(d2==0)),display_sign_change=int(sign(ddisp)!=sign(d1)),
                 historical_joint=int(d1<0 and dlddt>0),current_joint=int(d2<0 and dlddt>0)))
    for protocol,rows in group(pairs,'protocol'):
        for split in ('overall','pool','target','block'):
            for label,subset in ([('all',rows)] if split=='overall' else group(rows,split)):
                s=dict(protocol=protocol,split=split,label=label,n=len(subset))
                for method in ('historical','current'):
                    d=[r[method+'_delta'] for r in subset]
                    s.update({method+'_median':median(d), method+'_improved':sum(x<0 for x in d),
                              method+'_tied':d.count(0),method+'_worse':sum(x>0 for x in d),
                              method+'_joint':sum(r[method+'_joint'] for r in subset)})
                for k in ('strict_reversal','tie_disagreement','display_sign_change'):
                    s[k]=sum(r[k] for r in subset)
                s['median_strict_reversal']=int(s['historical_median']*s['current_median']<0)
                s['median_tie_disagreement']=int((s['historical_median']==0)!=(s['current_median']==0))
                summaries.append(s)
    return {'states.csv':states,'paired.csv':pairs,'summary.csv':summaries,
            'reversals.csv':[r for r in pairs if r['strict_reversal']]}


def holdout(r):
    return r['target_disjoint'] and not r['audit_geometry'] and r['id']==r['representative']


def comparison(labels, records12, records17=None):
    results = []
    for mid in sorted(records12.keys()|labels.keys()):
        r = records12.get(mid)
        label = labels.get(mid)
        valid = r and r['status']=='ok'
        row = dict(id=mid,target=mid.split('_')[0],reference=label if label is not None else '',
                   status_2012=r['status'] if r else 'no_matching_coordinates',
                   identity='exact_id' if r and label is not None else ('no_label' if r else 'no_coordinates'),
                   score_2012=r['score'] if valid else '',
                   error_2012=round(r['score']-label,2) if valid and label is not None else '')
        if records17 is not None:
            ctrl = records17.get(mid)
            assert bool(ctrl)==holdout(r)
            row.update({k:r[k] for k in ['target_disjoint','audit_id','audit_geometry','representative']})
            row.update(holdout=holdout(r),status_2017=ctrl['status'] if ctrl else 'outside_subset',
                       score_2017=ctrl.get('score','') if ctrl else '',
                       error_2017=round(ctrl['score']-label,2) if ctrl and ctrl['status']=='ok' else '')
        results.append(row)
    return results


def benchmark(subset,rows,era):
    for target,grouped in [('all',rows),*group(rows,'target')]:
        evaluable = [r for r in grouped if r['error_'+era]!='']
        err = [r['error_'+era] for r in evaluable]
        yield dict(subset=subset,target=target,era=era,attempted=len(grouped),scored=len(evaluable),
                   exact=err.count(0),within_one=sum(abs(x)<=1 for x in err),
                   median_signed=median(err),mean_signed=fmean(err),median_absolute=median(map(abs,err)),
                   mean_absolute=fmean(map(abs,err)),max_absolute=max(map(abs,err)),
                   spearman=spearman([r['reference'] for r in evaluable],[r['score_'+era] for r in evaluable]))


def comparison_tables():
    original = {r['published_id']:float(r['published_clash']) for r in b.rows(OUT/'round1_labels.csv')}
    r1 = comparison(original,{r['id']:r for r in records(OUT/'round1.jsonl.gz')})
    matched = [r for r in r1 if r['identity']=='exact_id']
    modern = {r['PZ']+'_'+r['Groups']+'_'+r['model']:float(r['clash']) for r in b.rows(b.SCORE_TABLE)}
    deposited = {r['id']:r for r in records(OUT/'external.jsonl.gz')}
    r5 = comparison({mid:modern[mid] for mid in deposited},deposited,
                    {r['id']:r for r in records(OUT/'external_2017.jsonl.gz')})
    independent = [r for r in r5 if r['holdout']]
    assert len(independent)==581 and len(matched)==38
    ext = [*benchmark('round_I_exact_id',matched,'2012'),
           *benchmark('round_V_disjoint_unique',independent,'2012'),
           *benchmark('round_V_disjoint_unique',independent,'2017'),
           *benchmark('round_V_all_deposited',r5,'2012')]
    return {'round1.csv':r1,'external.csv':r5,'external_summary.csv':ext}


def tables():
    return {**primary_tables(),**comparison_tables()}


if __name__=='__main__':
    for name,rows in tables().items():
        (OUT/name).write_text(csvtext(rows))
        print(name,len(rows))
