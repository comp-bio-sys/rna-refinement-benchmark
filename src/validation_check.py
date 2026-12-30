#!/usr/bin/env python3
"""Verify coverage, PDB hashes, residue tables, contact counts and matched event counts."""
from pathlib import Path
import csv,gzip,hashlib,json,math,collections
from validation_pairs import ROOT, OUT, read

def rows(path):
    with path.open() as f:return list(csv.DictReader(f))

def check(label,inputs,wanted,base=None):
    records=read(label)
    assert len(records)==len(wanted)==len(rows(OUT/(label+'.csv'))) and set(records)==set(wanted),label
    assert not json.loads((OUT/(label+'_errors.json')).read_text())
    res=collections.defaultdict(list)
    with gzip.open(OUT/(label+'_residues.csv.gz'),'rt') as f:
        for x in csv.DictReader(f):res[x['id']].append(x)
    events={}
    with gzip.open(OUT/(label+'_events.jsonl.gz'),'rt') as f:
        for line in f:
            rec=json.loads(line)
            events[rec['id']]=collections.Counter(e[0] for e in rec['events'])
            events[rec['id']]['clash05']=sum(e[0]=='clash' and e[1][0]>=0.5 for e in rec['events'])
    assert set(records)==set(res)==set(events)
    if base:
        post=read(label+'_matched')
        assert set(post)==set(records)
        baseline=read(base)
        runs=rows(ROOT/(str(inputs)+'_runs.csv'))
        log={(r.get('model_id') or r['id']):r for r in runs}
        assert set(log)==set(records)
    for mid,r in records.items():
        pdb=ROOT/inputs/(mid+'.pdb')
        assert hashlib.sha256(pdb.read_bytes()).hexdigest()==r['sha256']
        n=len(res[mid])
        assert n==int(r['n_residues']) and len(set((a['chain'],a['resseq']) for a in res[mid]))==n
        heavy=sum(l.startswith('ATOM  ') for l in pdb.read_text().splitlines())
        assert heavy==int(r['n_heavy']) and heavy+int(r['n_hydrogen'])==int(r['n_atoms'])
        assert events[mid]['clash']==int(r['n_clashes']) and events[mid]['clash05']==int(r['n_clashes_05'])
        for suffix in ('','_05'):
            assert math.isclose(float(r['clashscore'+suffix]),1000*int(r['n_clashes'+suffix])/int(r['n_atoms']))
        for k in ('bond','angle','suite','pucker'):
            valid=int(r[k+'_n']); bad=int(r[k+'_out'])
            assert 0<=bad<=valid
            assert bad==sum(int(x[k+'_out'] or 0) for x in res[mid])
            assert (not valid and not r[k+'_pct']) or math.isclose(float(r[k+'_pct']),100*bad/valid)
            if k in ('bond','angle'):
                assert bad==events[mid][k]
                assert valid==sum(int(x[k+'_n']) for x in res[mid])
            else:
                assert valid==sum(x[k+'_out']!='' for x in res[mid])
                assert int(r[k+'_missing'])==n-valid
            if base:
                pair=post[mid];pre=baseline[mid]
                assert int(pair[k+'_n'])+int(pair[k+'_before_only'])==int(pre[k+'_n'])
                assert int(pair[k+'_n'])+int(pair[k+'_after_only'])==valid
                assert int(pair[k+'_out_after'])-int(pair[k+'_out_before'])==int(pair[k+'_introduced'])-int(pair[k+'_fixed'])
        if base:
            assert log[mid]['status']=='ok'
            assert log[mid]['input_sha256']==pre['sha256'] and log[mid]['output_sha256']==r['sha256']
            assert math.isclose(float(pair['clashscore_change']),float(r['clashscore'])-float(pre['clashscore']),abs_tol=1e-12)
    return dict(models=len(records),residues=sum(map(len,res.values())),clashes=sum(e['clash'] for e in events.values()),
                unavailable_puckers=sum(int(r['pucker_missing']) for r in records.values()),
                incomplete_suites_including_starts=sum(int(r['suite_missing']) for r in records.values()))

def main():
    def ids(name):return (ROOT/'data'/(name+'.txt')).read_text().split()
    references=sorted(set(r['target'] for file in ('cohort.csv','modern_cohort.csv') for r in rows(ROOT/'data'/file)))
    tests={'before':('data/models',ids('audit')),'modern_before':('data/models',ids('modern')),
           'references':('data/references',references),'qrnas':('results/qrnas',ids('audit'),'before'),
           'modern_qrnas':('results/qrnas_modern',ids('modern'),'modern_before'),
           'qrnas100':('results/qrnas100',ids('sensitivity'),'before'),
           'openmm':('results/openmm',ids('panel'),'before'),
           'openmm_seed':('results/openmm_seed',ids('sensitivity'),'before')}
    stats={}
    for label,params in tests.items():
        stats[label]=check(label,*params)
        print(label,'OK',stats[label])
    smoke=read('smoke'); before=read('before')
    assert set(smoke)==set(ids('smoke'))
    for mid,r in smoke.items():
        assert all(r[k]==before[mid][k] for k in r if k!='validation_s')
    (OUT/'coverage_qc.json').write_text(json.dumps(stats,indent=2)+'\n')
if __name__=='__main__':main()
