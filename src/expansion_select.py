"""Rebuild independent reference chains and check the locked accession list."""
from modern_select import read,previous,aligner,interpret,sequence,pdb
from pathlib import Path
import math,csv,hashlib,gemmi,gzip,json,difflib
from coords import write
R=Path('data/expansion')
names='8ZNQ 9JA7 23JZ 9HRO 8ITS 8K7W 9XAL 9LKE 22MZ 9MFH'.split()
motifs=['AC mismatch','Theophylline aptamer','Pre-miR-6074 loop','Tobramycin switch','DUF-3268 junction','Broccoli aptamer','RhoBAST variant','Guanine-II switch','c-di-GMP-II switch','Cobalamin aptamer']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(f,rows):
    with (R/f).open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def norm(ref):
    sites=[dict(r[-1]) for r in ref]
    for k in ('P','OP1','OP2'):sites[0].pop(k,None)
    return sites
def main():
    for k in ['ref','references','ensembles','boltz/inputs']:(R/k).mkdir(exist_ok=True,parents=True)
    old,S=previous()
    for r in read(Path('data/modern/screening.csv')):
        if r['selection']=='included':S[r['code']]=r['sequence']
    for r in read(Path('data/cohort.csv')):S[r['target']]=r['sequence']
    cache=R/'depositions'
    d={};seen=set();sieve=[];mapped=[];sc=[]
    for item in json.loads((R/'rcsb.json').read_text())['result_set']:
        c=item['identifier'];f=cache/(c+'.cif.gz')
        b=gemmi.cif.read_file(str(f)).sole_block()
        assert b.find_value('_entry.id').upper()==c
        def info(k):return ' '.join(gemmi.cif.as_string(t) for t in b.find_values(k)).replace('\n',' ').strip()
        seq=''.join(info('_entity_poly.pdbx_seq_one_letter_code_can').split())
        date=min(b.find_values('_pdbx_audit_revision_history.revision_date'))
        st=gemmi.make_structure_from_block(b)
        exp=info('_exptl.method');res=round(st.resolution,3) or ''
        dois=list(b.find_values('_citation.pdbx_database_id_DOI'))
        doi=gemmi.cif.as_string(dois[0]).lower() if dois else ''
        title=info('_struct.title')
        org=info('_entity_src_nat.pdbx_organism_scientific') or info('_entity_src_gen.pdbx_gene_src_scientific_name') or info('_pdbx_entity_src_syn.organism_scientific')
        row=dict(code=c,length=len(seq),release=date,method=exp,resolution=res,doi=doi,sha256=sha(f),source='https://files.rcsb.org/download/'+f.name,selection='chosen' if c in names else 'not in purposive list')
        sieve.append(row)
        if c not in names:continue
        assert c not in old and c not in S and (not doi or doi not in seen)
        seen.add(doi)
        assert 25<=len(seq)<=100 and date>'2023-06-01' and set(seq)<=set('ACGU')
        assert 'SOLUTION NMR' in exp or ('X-RAY' in exp and 0<res<=3)
        lig=sorted({r.name for ch in st[0] for r in ch if not r.is_water() and r.entity_type!=gemmi.EntityType.Polymer})
        refs=[];links=[]
        for m in st:
            for ch in m:
                for j in reversed(range(len(ch))):
                    if ch[j].entity_type!=gemmi.EntityType.Polymer:del ch[j]
            ref=interpret(m);assert sequence(ref)==seq
            sites=norm(ref)
            links.extend(math.dist(x["O3'"],y['P']) for x,y in zip(sites,sites[1:]))
            refs.append(ref)
        assert max(links)<=4.
        base=refs[0]
        for j,r in enumerate(base):mapped.append(dict(code=c,position=j+1,base=r[0],source_chain=r[1],author_position=r[2]))
        (R/'ref'/(c+'.pdb')).write_text(pdb(base)+'END\n')
        write(R/'references'/('X_'+c+'.pdb'),seq,norm(base))
        models=''.join(f'MODEL     {j:4d}\n'+pdb(s)+'ENDMDL\n' for j,s in enumerate(refs,1))+'END\n'
        (R/'ensembles'/(c+'.pdb.gz')).write_bytes(gzip.compress(models.encode(),mtime=0))
        (R/'boltz/inputs'/(c+'.yaml')).write_text(f'version: 1\nsequences:\n  - rna:\n      id: A\n      sequence: {seq}\n')
        d[c]=dict(**row,sequence=seq,conformers=len(refs),title=title,organism=org,motif=motifs[names.index(c)],removed_components=' '.join(lig),max_link_A=max(links),reference_sha256=sha(R/'references'/('X_'+c+'.pdb')))
    for c in names:
        seq=d[c]['sequence']
        for k,s in {**S,**{j:d[j]['sequence'] for j in names if j!=c}}.items():
            if not s:continue
            local=difflib.SequenceMatcher(None,seq,s,autojunk=False).find_longest_match().size
            sim=1+aligner.score(seq,s)/max(len(seq),len(s))
            sc.append(dict(code=c,other=k,other_set='new' if k in names else 'prior',other_length=len(s),similarity=sim,longest_exact=local,contains=int(local==min(len(s),len(seq)))))
            assert sim<.8,(c,k,sim)
    save('candidates.csv',sieve);save('mapping.csv',mapped);save('similarity.csv',sc);save('targets.csv',[d[k] for k in names])
    for c in names:print(c,d[c]['length'],d[c]['motif'],d[c]['conformers'],d[c]['doi'],max(round(x['similarity'],3) for x in sc if x['code']==c))
if __name__=='__main__':main()
