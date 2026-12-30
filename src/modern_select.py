#!/usr/bin/env python3
"""Outcome-blind paired selection from RNA3D-Decoy, Zenodo 23086377, Level 1.

Select up to 30 unique targets (25–100 nt) from a fixed sample per predictor.
Priority order is post-Boltz-cutoff, post-Chai-only, then older. Within each
tier use diffraction or EM resolution <= 3 A first, then solution NMR,
breaking ties by resolution, more recent release, and PDB ID. Exclude targets
with >=90% global similarity to any public-panel reference or selected chain,
where similarity = 1 - unit-cost edit distance / longer sequence length.
Only reference metadata, sequence, and coordinate completeness enter eligibility.
All reference conformers are preserved for sensitivity checks, with the first
deposited conformer designated for the main paired comparison.
"""
from pathlib import Path
from collections import Counter
import csv, datetime, gzip, hashlib, math
import gemmi
from Bio.Align import PairwiseAligner
from modern_fetch import ROOT,CACHE,OUT,DOI

PROTOCOL='3_200_1_0'
MODELS={'boltz':'Boltz-2','chai':'Chai-1'}
SUGAR="O5' C5' C4' O4' C3' O3' C2' O2' C1'".split()
PHOS='P OP1 OP2'.split()
BASES={k:v.split() for k,v in {
'A':'N9 C8 N7 C5 C6 N6 N1 C2 N3 C4',
'G':'N9 C8 N7 C5 C6 O6 N1 C2 N2 N3 C4',
'C':'N1 C2 O2 N3 C4 N4 C5 C6',
'U':'N1 C2 O2 N3 C4 O4 C5 C6'}.items()}
aligner=PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def similar(x,y):
    # Unit-cost Levenshtein identity. A length difference above 10% is sufficient.
    return min(len(x),len(y))>=0.9*max(len(x),len(y)) and 10*(-aligner.score(x,y))<=max(len(x),len(y))
def write(name,rows):
    with (OUT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader(); writer.writerows(rows)
def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def previous():
    bypath={}
    for pool in ('puzzles','casp'):
        for r in read(ROOT/f'data/{pool}/manifest.csv'):
            bypath[r['reference_path']]=r['reference_id']
    sequences={}
    for path,code in bypath.items():
        chains={}
        for l in (ROOT/path).read_text().splitlines():
            if l.startswith('ENDMDL'): break
            if l.startswith(('ATOM  ','HETATM')) and l[17:20].strip() in BASES:
                chains.setdefault(l[21],{})[l[22:27]]=l[17:20].strip()
        for k,r in chains.items():
            sequences[code+':'+k]=''.join(r.values())
    return set(bypath.values()),sequences

def interpret(model):
    """Retain full heavy-atom sites, accepting only canonical single-chain residues."""
    chains=[c for c in model if any(r.name in BASES for r in c)]
    if len(chains)!=1:raise ValueError('chain count')
    residues=[r for r in chains[0] if not r.is_water()]
    result=[]
    for j,r in enumerate(residues):
        if r.name not in BASES:raise ValueError('noncanonical residue')
        sites={}
        for a in r:
            if a.is_hydrogen() or a.occ<=0:continue
            n=a.name.replace('*',"'")
            n={'O1P':'OP1','O2P':'OP2','O3P':'OP3'}.get(n,n)
            if n in sites:raise ValueError('alternative or duplicate site')
            xyz=(a.pos.x,a.pos.y,a.pos.z)
            if not all(map(math.isfinite,xyz)):raise ValueError('nonfinite coordinates')
            sites[n]=xyz
        names=SUGAR+BASES[r.name]
        if j>0 or any(a in sites for a in PHOS):names=PHOS+names
        if not set(names)<=sites.keys():raise ValueError('missing heavy atoms')
        if set(sites)-set(names)-{'OP3'}:raise ValueError('extra heavy atoms')
        result.append((r.name,chains[0].name,str(r.seqid),[(n,sites[n]) for n in names]))
    return result

def pdb(residues):
    lines=[]
    for res,(base,chain,seqid,items) in enumerate(residues,1):
        for name,(x,y,z) in items:
            lines.append(f'ATOM  {len(lines)+1:5d} {(" "+name):4s} {base:>3} A{res:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name[0]:>2}')
    return '\n'.join(lines+['TER',''])

def sequence(coords):return ''.join(r[0] for r in coords)
def cif(code,kind):
    return gemmi.cif.read_file(str(CACHE/kind/(code+'.cif'))).sole_block()
def first_ref(code,record):
    block=cif(code,'native')
    if block.find_value('_entry.id').upper()!=code:raise ValueError('reference ID mismatch')
    seqs=[''.join(gemmi.cif.as_string(x).split()) for x in block.find_values('_entity_poly.pdbx_seq_one_letter_code_can')]
    methods=[gemmi.cif.as_string(x) for x in block.find_values('_exptl.method')]
    released=min(block.find_values('_pdbx_audit_revision_history.revision_date'),default='')
    if not released:raise ValueError('release unavailable')
    record.update(method=' + '.join(methods),release=released,post_boltz_cutoff=int(released>'2023-06-01'),
                  post_chai_cutoff=int(released>'2021-01-12'))
    if len(seqs)!=1 or not set(seqs[0])<=set(BASES):raise ValueError('noncanonical or multiple polymers')
    record.update(length=len(seqs[0]),sequence=seqs[0])
    if not 25<=len(seqs[0])<=100:raise ValueError('length')
    st=gemmi.make_structure_from_block(block)
    record.update(n_conformers=len(st),resolution=round(st.resolution,3) if st.resolution else '')
    if 'SOLUTION NMR' not in methods:
        if not {'X-RAY DIFFRACTION','ELECTRON MICROSCOPY'}.intersection(methods):raise ValueError('experimental method')
        if not 0<st.resolution<=3:raise ValueError('resolution')
    ref=interpret(st[0])
    if sequence(ref)!=seqs[0]:raise ValueError('reference sequence gap or mismatch')
    return ref

def read_predictions(code,seq):
    for kind in MODELS:
        if not (CACHE/kind/(code+'.cif')).exists():raise ValueError('fixed '+kind+' sample unavailable')
        coords=interpret(gemmi.make_structure_from_block(cif(code,kind))[0])
        if sequence(coords)!=seq:raise ValueError('prediction sequence mismatch')
        yield kind,coords

def priority(r):
    return (-r['post_boltz_cutoff']-r['post_chai_cutoff'],int('SOLUTION NMR' in r['method']),
             r['resolution'] or 99,-datetime.date.fromisoformat(r['release']).toordinal(),r['code'])

def main():
    archive=read(OUT/'archive_members.csv')
    indexed={(r['code'],r['kind']):r for r in archive}
    for (code,kind),r in indexed.items():
        if hashlib.sha256((CACHE/kind/(code+'.cif')).read_bytes()).hexdigest()!=r['sha256']:
            raise ValueError(f'Checksum mismatch for {code} {kind}')
    existing,sequences=previous()
    candidates=[];ledger=[];matched=[]
    for code in sorted(k for k,kind in indexed if kind=='native'):
        r=dict(code=code,method='',release='',post_boltz_cutoff='',post_chai_cutoff='',length='',
               sequence='',n_conformers='',resolution='',selection='',similar_to='')
        ledger.append(r)
        try:
            ref=first_ref(code,r)
            if code in existing:raise ValueError('existing public PDB ID')
            overlap=next((k for k,s in sequences.items() if similar(r['sequence'],s)),None)
            if overlap:
                r['similar_to']=overlap
                raise ValueError('similar to public reference')
            pred=dict(read_predictions(code,r['sequence']))
            candidates.append((r,ref,pred))
        except ValueError as ex:r['selection']=str(ex)
    for r,ref,pred in sorted(candidates,key=lambda x:priority(x[0])):
        overlap=next((item[0]['code'] for item in matched if similar(r['sequence'],item[0]['sequence'])),None)
        if overlap:r['selection']='similar to retained target';r['similar_to']=overlap;continue
        if len(matched)>=30:r['selection']='outside first 30 eligible';continue
        r['selection']='included';matched.append((r,ref,pred))
    write('screening.csv',ledger)
    print(Counter(r['selection'] for r in ledger))
    if not matched:raise ValueError('No matching predictions')
    for folder in ('ref','pred','ensembles'): (OUT/folder).mkdir(exist_ok=True)
    records=[];mapping=[];members=[]
    for r,ref,pred in matched:
        code=r['code']; target='M_'+code
        rf=OUT/'ref'/(code+'.pdb')
        rf.write_text(pdb(ref)+'END\n')
        native=gemmi.make_structure_from_block(cif(code,'native'))
        content=[]
        for i,m in enumerate(native,1):
            alternative=interpret(m)
            if sequence(alternative)!=r['sequence']:raise ValueError(f'Conformer mismatch {code}')
            content.append(f'MODEL     {i:4d}\n'+pdb(alternative)+'ENDMDL\n')
        ensemble=OUT/'ensembles'/(code+'.pdb.gz')
        ensemble.write_bytes(gzip.compress((''.join(content)+'END\n').encode(),mtime=0))
        for kind,coords in [('native',ref)]+list(pred.items()):
            members.append(indexed[code,kind])
            for i,(base,chain,num,atoms) in enumerate(coords,1):
                mapping.append(dict(code=code,source=kind,original_chain=chain,original_residue=num,base=base,
                                    normalized_chain='A',normalized_residue=i))
            if kind=='native':continue
            group=MODELS[kind];mid=target+'_'+kind
            pf=OUT/'pred'/(mid+'.pdb');pf.write_text(pdb(coords)+'END\n')
            records.append(dict(model_id=mid,pool='RNA3D-Decoy',target=target,group=group,rank=1,
                                method_family='deep learning',length=r['length'],reference_id=code,
                                resolution=r['resolution'],reference_path=str(rf.relative_to(ROOT)),model_path=str(pf.relative_to(ROOT)),
                                source_url='https://doi.org/'+DOI,submission_mode='archived prediction',lab=group,
                                reference_chain='A',prior_refinement='unknown',experiment=r['method'],release=r['release'],
                                post_boltz_cutoff=r['post_boltz_cutoff'],post_chai_cutoff=r['post_chai_cutoff'],
                                conformers=len(native),ensemble_path=str(ensemble.relative_to(ROOT)),sample_index=0,
                                recycling_rounds=3,diffusion_steps=200,seed=1,archive_member=indexed[code,kind]['member']))
    write('manifest.csv',records);write('residue_map.csv',mapping);write('selected_members.csv',members)
    print('Selected by release stratum, method',Counter((r['post_boltz_cutoff'],r['post_chai_cutoff'],r['method']) for r,_,_ in matched))
    print('Selected',len(records),'models:',[r['code'] for r,_,_ in matched])
if __name__=='__main__':main()
