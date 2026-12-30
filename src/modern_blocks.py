#!/usr/bin/env python3
"""Group references sharing the primary citation DOI without altering selection."""
from modern_select import read, write, OUT, cif
import gzip

def main():
    grouped={}; entries=[]
    for r in read(OUT/'manifest.csv'):
        if r['group']!='Boltz-2':continue
        code=r['reference_id']
        b=cif(code,'native')
        byid=dict(zip(b.find_values('_citation.id'),b.find_values('_citation.pdbx_database_id_DOI')))
        doi=byid.get('primary','').lower()
        if doi in ('?','.'):doi=''
        group=grouped.setdefault(doi or code,r['target'])
        ref=(OUT/'ref'/(code+'.pdb')).read_text().split('END')[0]
        with gzip.open(OUT/'ensembles'/(code+'.pdb.gz'),'rt') as f: ens=f.read()
        if ens.count('ENDMDL')!=int(r['conformers']) or ens.split('ENDMDL')[0].split('\n',1)[1]!=ref:
            raise ValueError(f'Bad reference ensemble for {code}')
        entries.append(dict(target=r['target'],reference_id=code,study_block=group,primary_doi=doi,
                            resolution=r['resolution'],experiment=r['experiment'],conformers=r['conformers'],
                            post_both_cutoffs=r['post_boltz_cutoff']))
    write('study_blocks.csv',entries)
    print(f'{len(entries)} targets, {len(grouped)} citation blocks, {sum(int(x["conformers"]) for x in entries)} conformers.')
if __name__=='__main__':main()
