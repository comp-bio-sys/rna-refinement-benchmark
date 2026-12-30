"""Reference-only historical overlap check on RNA-containing PDB entries.
No alignments or model structures are transmitted. No training membership is inferred."""
from pathlib import Path
from collections import defaultdict
from Bio.Align import PairwiseAligner
import hashlib,csv,gzip,json
D=Path('data/expansion')
H=D/'history'
F=Path('work/expand/pdb_seqres.txt.gz')
def read(p):
    with open(p) as fh:return list(csv.DictReader(fh))
def save(p,rows):
    with p.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
aligner=PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def nearest(q,lib):
    # Longest exact substring, without restricting reference chain length.
    # An exact substring longer than the current best must contain an
    # exact match of length best+1. Compare longest candidates first.
    local=-1;lc='';g=(-1,'');glen=0;matches=set();identical=set()
    for seq,names in lib.items():
        accession=names[0]
        if q in seq:
            matches.update(names)
            if seq==q:identical.update(names)
        for k in range(min(len(seq),len(q)),local,-1):
            if k<=0:break
            if any(q[j:j+k] in seq for j in range(len(q)-k+1)):
                lc=accession;local=k;break
        # The length ratio bounds unit-cost global edit similarity from above.
        if min(len(seq),len(q))<g[0]*max(len(seq),len(q)):continue
        sim=1+aligner.score(q,seq)/max(len(q),len(seq))
        if sim>g[0] or sim==g[0] and accession<g[1]:
            g=(sim,accession);glen=len(seq)
    return dict(nearest=g[1],nearest_length=glen,max_global_similarity=g[0],exact_length_and_sequence=len(identical),full_query_contained=len(matches),
        longest_exact=local,longest_fraction=local/len(q),longest_example=lc)
def main():
    frozen={k:set((H/(k+'_accessions.txt')).read_text().split()) for k in ['chai','boltz']}
    assert frozen['chai']<=frozen['boltz']
    d=defaultdict(list)
    with gzip.open(F,'rt') as h:
        for header in h:
            seq=next(h).strip()
            assert header.startswith('>') and not seq.startswith('>')
            if ' mol:na ' not in header:continue
            key=header[1:].split()[0];pdb=key.split('_')[0].upper()
            if pdb not in frozen['boltz'] or not seq:continue
            if 'T' in seq:continue
            d[pdb].append((key,seq))
    new={r['code']:r['sequence'] for r in read(D/'targets.csv')}
    old={r['reference_id']:r['sequence'] for r in read(Path('data/modern_cohort.csv')) if r['reference_id'] in ['8JHP','8SCF','8UPT','9OBM']}
    overview=[];out=[]
    for label,refs in frozen.items():
        lib=defaultdict(list)
        for c in sorted(refs):
            for key,seq in d.get(c,[]):lib[seq].append(key)
        overview.append(dict(cutoff=label,accessions=len(refs),with_na_without_T=len(refs&d.keys()),chains=sum(map(len,lib.values())),unique_sequences=len(lib),pdb_seqres_sha256=hashlib.sha256(F.read_bytes()).hexdigest()))
        print(overview[-1],flush=True)
        for c,q in {**new,**old}.items():
            stats=nearest(q,lib)
            out.append(dict(set='replication' if c in new else 'discovery',code=c,cutoff=label,length=len(q),**stats))
            print(label,c,round(stats['max_global_similarity'],3),stats['longest_exact'],stats['full_query_contained'],flush=True)
    save(H/'coverage.csv',overview);save(H/'neighbours.csv',out)
if __name__=='__main__':main()
