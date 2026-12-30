"""Audit archived public inputs or fetch public records into a separate working copy."""
from pathlib import Path
import argparse, csv, hashlib, io, json, shutil, subprocess, tarfile, urllib.parse
from exposure4_rfam import R,W,D,save,read
from exposure4_evidence import digest
BASE='https://ftp.ebi.ac.uk/pub/databases/Rfam/14.9/'
CONDA='https://conda.anaconda.org/bioconda/osx-arm64/infernal-1.1.5-pl5321hd34ca47_4.tar.bz2'
PDB='https://files.rcsb.org/pub/pdb/derived_data/pdb_seqres.txt.gz'
def mapping():
    urls={'Rfam.cm.gz':BASE+'Rfam.cm.gz','Rfam.seed.gz':BASE+'Rfam.seed.gz','Rfam.pdb.gz':BASE+'Rfam.pdb.gz',
          'infernal.tar.bz2':CONDA,'pdb_seqres.txt.gz':PDB,
          'boltz_hf.json':'https://huggingface.co/api/models/boltz-community/boltz-2'}
    trees=read(R/'source_tree.csv')
    for key,repo in [('boltz','jwohlwend/boltz'),('chai','chaidiscovery/chai-lab')]:
        root='https://api.github.com/repos/'+repo
        for seq in ('main','release'):
            version=next(t['commit'] for t in trees if t['version']==seq and t['model']==key)
            urls[key+'_'+seq+'.json']=root+'/git/trees/'+version+'?recursive=1'
            if key=='boltz' and seq=='main':
                base='https://raw.githubusercontent.com/'+repo+'/'+version+'/'
                for f in ('validation_ids.txt','test_ids.txt','casp15_ids.txt'):urls[f]=base+'scripts/train/assets/'+f
                urls['training.md']=base+'docs/training.md'
        urls[key+'_releases.json']=root+'/releases'
        q=next(r['strict_query'] for r in read(R/'boundaries.csv') if r['window']==key)
        urls[key+'_strict_ids.json']='https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(q)
    ids=sorted(r['code'] for r in read(R/'dated_exemplars.csv'))
    for i in range(0,len(ids),15):
        urls[f'pdbe_{i:03}.json']='https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/'+','.join(ids[i:i+15]).lower()
    return urls
def source(name):
    p=W/name
    if name=='pdb_seqres.txt.gz' and (W.parent/'expand'/name).exists():p=W.parent/'expand'/name
    return p
def recover(name,path,url):
    tmp=path.with_suffix(path.suffix+'.part')
    subprocess.run(['curl','-fsSL','--retry','3','--max-time','240','-o',tmp,url],check=True)
    tmp.replace(path)
def freeze_inputs():
    base=R.parents[1]
    files=[D/'targets.csv']
    files+=[D/'history'/t for t in ('chains.jsonl.gz','neighbours.csv','coverage.csv','chai_accessions.txt','boltz_accessions.txt')]
    files+=[R.parent/'expanded'/t for t in ('attempts.csv','reversal.csv')]
    files+=[R.parent/k/(p+'paired.csv') for k in ('expanded','seed2') for p in ('','controls_')]
    files+=[R/t for t in ('sources.csv','target_dates.csv','dated_exemplars.csv','family_hits.csv','family_pdb.csv',
               'family_queries.csv','boundaries.csv','pdb_tracebacks.csv.gz','rfam_tracebacks.csv.gz','rfam_seed_index.csv.gz',
               'public_split_ids.csv','release_assets.csv','source_tree.csv','weight_assets.csv','shuffle_controls.csv',
               'rfam_shuffle_controls.csv','optimal_ties.csv')]
    save(R/'frozen_inputs.csv',[dict(path=str(p.relative_to(base)),sha256=digest(p)) for p in files])
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--record',action='store_true',help='Write public source inventory from local cache.')
    mode.add_argument('--fetch',action='store_true',help='Download missing materials, checking digests before use.')
    args=parser.parse_args()
    urls=mapping()
    if args.record:
        save(R/'sources.csv',[dict(name=k,url=v,bytes=source(k).stat().st_size,sha256=digest(source(k))) for k,v in urls.items()])
    if args.fetch:
        W.mkdir(parents=True,exist_ok=True)
        for t in read(R/'boundaries.csv'):
            q=W/(t['window']+'_strict_query.json')
            if not q.exists():q.write_text(t['strict_query'])
    manifest=read(R/'sources.csv')
    assert set(urls)=={r['name'] for r in manifest}
    for t in manifest:
        name=t['name'];path=source(name)
        assert urls[name]==t['url']
        if not path.exists() and args.fetch:recover(name,path,urls[name])
        if not path.exists():raise SystemExit('Missing cached material '+name)
        if digest(path)!=t['sha256']:
            # Live web API metadata (counters, dates or response ordering) can change.
            # Never silently replace an experimental sequence database or software.
            if name.endswith('.json') and args.fetch:
                print('Updated API response. Check derived records against the frozen release:',name,flush=True)
            else:raise SystemExit('Different source digest for '+name+'. Obtain the historical file to reproduce the original scan.')
    if args.fetch:
        with tarfile.open(W/'infernal.tar.bz2','r:bz2') as arc:
            (W/'bin').mkdir(exist_ok=True)
            for tag in ('bin/cmpress','bin/cmscan'):
                if (W/tag).exists():continue
                with arc.extractfile(tag) as x,(W/tag).open('xb') as y:shutil.copyfileobj(x,y)
                (W/tag).chmod(0o755)
    if args.record:freeze_inputs()
    print('Checked',len(manifest),'public sources.')
if __name__=='__main__':main()
