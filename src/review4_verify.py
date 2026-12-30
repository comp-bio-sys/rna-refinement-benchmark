"""Independent counts, reference bounds and historical clash comparisons."""
from pathlib import Path
import csv,gzip,json,math
import localclash4 as client
import localclash4_extension as ext
OUT=client.OUT
def rows(name):
    with open('results/'+name+'.csv') as f:return list(csv.DictReader(f))
def digest(records):
    return client.sha(json.dumps(records,ensure_ascii=True,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def signatures():
    doc={}
    for name in ('records','extension'):
        r=json.loads((OUT/(name+'.json')).read_bytes())
        doc[name]={'n':len(r['records']),'canonical_rows_sha256':digest(r['records'])}
    return doc
def main():
    client.verify();ext.verify()
    saved=json.loads((OUT/'first_pass.json').read_text())
    assert signatures()==saved
    archived=list(map(json.loads,gzip.open('results/rnaqua4/primary.jsonl.gz','rt')))
    primary=json.loads((OUT/'records.json').read_text())
    more=json.loads((OUT/'extension.json').read_text())
    for k in ('reduce_sha256','probe_sha256'):
        assert primary[k]==more[k] and {a[k] for a in archived}=={primary[k]}
    study=primary['records'][:450]+more['records']
    assert len(study)==len({r['name'] for r in study})==987
    assert sum(r['natoms'] for r in study)==1234818
    assert sum(r['n_occupancy_reset'] for r in study)==0
    lookup={r['input_sha256']:r for r in study}
    for a in archived:
        x=lookup[a['input_sha256']]
        assert x['n_atoms']==a['n_atoms'] and x['n_clashes']==a['n_clashes'] and x['reported']==a['score']
    d=rows('localclash4/challenge_sensitivity')
    assert len(d)==36
    f=rows('localclash4/paired_definitions')
    assert len(f)==787
    a=rows('review4/mapped_scores')
    for r in d:
        k=r['protocol']
        variant={'qrnas_std':'standard','openmm':'vacuum'}.get(k,k)
        delta={v['id']:float(v[r['metric']]) for v in a if v['scenario']=='deposited' and v['protocol']==variant}
        clash={v['id']:float(v[r['clash']])<0 for v in f if v['panel']=='challenge' and v['protocol']==k}
        assert len(clash)==150 and len(delta)==134 and delta.keys()<=clash.keys()
        C=sum(clash.values());N=sum(t>0 for t in delta.values())
        assert C==int(r['clash_down']) and N==int(r['mapped_gains'])
        def check(name,v):assert math.isclose(float(r[name]),v,abs_tol=1.e-10),(name,r,v)
        check('gap_min_pp',100*(C-N-16)/150);check('gap_max_pp',100*(C-N)/150)
        for side in ['min','max']:
            s=0
            for key,yes in clash.items():
                gain=delta[key]>0 if key in delta else (yes==(side=='max'))
                if gain:s+=1/C if yes else -1/(150-C)
            check('conditional_'+side+'_pp',s*100)
    for k in ['full','portable']:
        row,=[r for r in rows('review4/conformer_bounds') if r['group']==k and r['subset']=='family' and r['protocol']=='qrnas']
        assert row['complete']=='5' and row['first_gain']=='1' and row['first_both_seeds_gain']=='0' and row['any_comparison_above005']=='0'
    print('Verified two client passes, executable identity, 987 atom payloads, reference bounds and subsets.')
if __name__=='__main__':main()
