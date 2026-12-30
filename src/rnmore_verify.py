"""Read-only, standard-library audit of the supplementary RNAdvisor results."""
from pathlib import Path
import math, gzip, hashlib, csv, json, statistics, collections
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/rnmore'
if not __debug__:raise SystemExit('Run with assertions enabled')
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def records(p):
    with gzip.open(OUT/p,'rt') as f:
        for line in f:yield json.loads(line)
def digest(b):return hashlib.sha256(b).hexdigest()
def equal(a,b,tol=1e-12):return math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol)
def numbers(a):return [float(x) for x in a if x!='']
def table(p):return read(OUT/p)
def check():
    ids=set((ROOT/'data/panel.txt').read_text().split())
    smoke=set((ROOT/'data/smoke.txt').read_text().split())
    assert len(ids)==150 and len(smoke)==3
    for f in ['smoke_mc.csv','smoke_ost.csv']:
        data=table(f)
        assert len(data)==3 and {row['id'] for row in data}==smoke
    for s in table('smoke_ost.csv'):
        assert round(float(s['ost_default_full']),3)==float(s['rnadvisor_lddt'])
        assert equal(s['ost_unchecked_full'],s['ost_symmetry'])
    expected={(i,s) for i in ids for s in ('before','qrnas','openmm')}
    m=table('all_mc.csv');mc={(r['id'],r['stage']):r for r in m}
    assert len(mc)==len(m)==756 and expected<=mc.keys()
    raw={x['pdb']:digest(x['stdout'].encode()) for x in records('mc_records.jsonl.gz')}
    assert len(raw)==805
    for r in m:
        for col,hashcol in [('source','sha256'),('reference','ref_sha256')]:
            assert digest((ROOT/r[col]).read_bytes())==r[hashcol]
        assert raw[r['pdb']]==r['mcout_sha256'] and raw[r['refpdb']]==r['ref_mcout_sha256']
        assert equal(r['rnadvisor_rmsd_A'],r['primary_rmsd_A'],1e-4)
        assert equal(abs(float(r['rnadvisor_rmsd_A'])-float(r['primary_rmsd_A'])),r['abs_rmsd_difference_A'])
        for tag in ['all','wc','nwc','stack']:
            a,b,c=[int(r[f'mc_{tag}_{x}']) for x in ['n_model','n_ref','tp']]
            assert 0<=c<=min(a,b)
            inf=r['mc_inf_'+tag]
            if a*b: assert equal(inf,c/math.sqrt(a*b))
            else: assert inf=='' and tag!='all'
        for key in ['n_model','n_ref','tp']:
            assert int(r['mc_all_'+key])==sum(int(r[f'mc_{tag}_{key}']) for tag in ['wc','nwc','stack'])
    o=table('panel_ost.csv');ost={(r['id'],r['stage']):r for r in o}
    assert len(o)==450 and set(ost)==expected
    raw={x['pdb']:x for x in records('ost_records.jsonl.gz')}
    assert len(raw)==450
    for key,r in ost.items():
        d=raw[r['pdb']];hj=d['helper'];cj=d['controls']
        for field in ['pdb','refpdb','sha256','ref_sha256']:assert d[field]==r[field]==mc[key][field]
        assert hj['status']=='SUCCESS' and hj['ost_version']=='2.9.2' and hj['chain_mapping']=={'A':'A'}
        assert not hj['inconsistent_residues'] and not hj['lddt_no_stereochecks'] and hj['lddt_inclusion_radius']==15
        assert hj['aln'][0].splitlines()[1]==hj['aln'][0].splitlines()[3]
        assert hj['model']=='/in/'+r['pdb'] and hj['reference']=='/in/'+r['refpdb']
        for col,field in [('rnadvisor_lddt','lddt'),('rnadvisor_bb','bb_lddt')]:assert equal(r[col],hj[field])
        for kind in ['model','reference']:
            for name in ['clashes','bad_bonds','bad_angles']:
                assert int(r[f'ost_{kind}_{name}'])==len(hj[kind+'_'+name])
        for field in ['fixed','symmetry','bb']:assert equal(r['ost_'+field],cj[field])
        assert equal(r['primary_lddt'],cj['fixed'],1e-4)
        assert equal(round(cj['bb'],3),r['rnadvisor_bb'])
        assert equal(round(cj['symmetry'],3),r['ost_symmetry_rounded'])
        assert equal(round(float(r['primary_lddt']),3),r['primary_rounded'])
    pairs=table('paired.csv');summ=table('summary.csv')
    assert len(pairs)==300 and len(summ)==30
    for protocol in ['qrnas','openmm']:
        rows=[r for r in pairs if r['protocol']==protocol]
        assert len(rows)==150 and {r['id'] for r in rows}==ids
        main={r['id']:r for r in read(ROOT/f'results/tables/paired_{protocol}.csv')}
        for r in rows:
            x=main[r['id']]
            assert equal(r['d_clashscore'],x['d_clashscore']) and r['block']==x['block'] and r['clash_gain']==x['clash_gain']
        for s in [x for x in summ if x['protocol']==protocol]:
            k=s['metric'];changes=[];clashes=[]
            for r in rows:
                a,b=r['before_'+k],r['after_'+k]
                value=r['delta_'+k]
                for val,stage in [(a,'before'),(b,protocol)]:
                    key=(r['id'],stage)
                    z=ost[key].get(k,mc[key].get(k))
                    assert val==z or (val and z and equal(val,z)),(key,k,val,z)
                if a and b:
                    assert equal(float(b)-float(a),value)
                    changes.append(float(value));clashes.append(int(r['clash_gain']))
                else: assert not value
            direction=-1 if k.endswith('_A') else 1
            assert len(changes)==int(s['valid']) and sum(clashes)==int(s['lower_clashscore_valid'])
            for comparison,name in [(1,'improved'),(0,'unchanged'),(-1,'worse')]:
                ix=[i for i,y in enumerate(changes) if ((y>0)-(y<0))*direction==comparison]
                assert len(ix)==int(s[name])
                if comparison:assert sum(clashes[i] for i in ix)==int(s['lower_clashscore_and_'+name])
            assert equal(statistics.mean(changes),s['mean_change'])
            assert equal(statistics.median(changes),s['median_change'])
    screens=table('screening.csv')
    assert len(screens)==24
    for row in screens:
        matches=[]
        for r in pairs:
            if r['protocol']!=row['protocol']:continue
            def flagged(stage,role='model'):
                osrow=ost[(r['id'],stage)]
                return any(int(osrow['ost_'+role+'_'+k]) for k in ('clashes','bad_bonds','bad_angles'))
            label=('none','before_only','after_only','both')[int(flagged('before'))+2*int(flagged(r['protocol']))]
            if label==row['ost_model_diagnostics']:matches.append((float(r['delta_'+row['metric']]),flagged('before','reference')))
        assert len(matches)==int(row['n']) and sum(flag for v,flag in matches)==int(row['with_reference_diagnostics'])
        vals=[v for v,flag in matches]
        assert [sum(v>0 for v in vals),sum(v<0 for v in vals),sum(v==0 for v in vals)]==[int(row[k]) for k in ['increased','decreased','tied']]
        if vals:assert equal(statistics.mean(vals),row['mean_change']) and equal(statistics.median(vals),row['median_change'])
    if (OUT/'rnaqua_offline.json').is_file():
        test=json.loads((OUT/'rnaqua_offline.json').read_text())
        assert test['network']=='none' and test['study_files_mounted']==0 and test['raw_exit']==1
        assert test['helper_result']=='NaN' and not test['raw_xml_produced'] and 'UnknownHostException' in test['error']
    print('Verified 756 RMSD and INF states, 805 annotations, 450 OpenStructure records, 300 paired comparisons and 30 summary rows.')
if __name__=='__main__':check()
