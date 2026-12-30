#!/usr/bin/env python3
"""Flag placeholder coordinates and grossly stretched heavy-atom bonds for sensitivity analyses.
A long bond is an input anomaly flag only. It does not modify the frozen cohort.
"""
from pathlib import Path
import math,csv
from coords import read
ROOT=Path(__file__).resolve().parents[1]
common="P-OP1 P-OP2 P-O5' O5'-C5' C5'-C4' C4'-O4' C4'-C3' C3'-O3' C3'-C2' C2'-O2' C2'-C1' C1'-O4' N1-C2 C2-N3 N3-C4 C4-C5 C5-C6 C6-N1"
purine=" C1'-N9 N9-C8 C8-N7 N7-C5 C4-N9"
specific={'A':purine+' C6-N6','G':purine+' C6-O6 C2-N2','C':" C1'-N1 C2-O2 C4-N4",'U':" C1'-N1 C2-O2 C4-O4"}
def audit(path):
    keys,s,atoms=read(path)
    zero=[];bonds=[]
    for i,(base,rec) in enumerate(zip(s,atoms)):
        for atom,xyz in rec.items():
            if xyz==[0.,0.,0.]:zero.append(f'{i+1}_{atom}')
        for bond in (common+specific[base]).split():
            a,b=bond.split('-')
            if a in rec and b in rec:
                bonds.append((math.dist(rec[a],rec[b]),f'{i+1}_{bond}'))
        if i and 'P' in rec and "O3'" in atoms[i-1]:
            bonds.append((math.dist(atoms[i-1]["O3'"],rec['P']),f"{i}_{i+1}_O3'-P"))
    max_d,name=max(bonds)
    return dict(id=path.stem,origin_sites='|'.join(zero),bonds_over_4A=sum(x>4 for x,_ in bonds),
                max_bond_name=name,max_bond_A=round(max_d,4))
if __name__=='__main__':
    rows=[]
    for cohort,folder in [('audit','models'),('modern','models'),('references','references')]:
        ids=(ROOT/'data'/(cohort+'.txt')).read_text().splitlines() if cohort!='references' else sorted(f.stem for f in (ROOT/'data/references').glob('*.pdb'))
        for key in ids:
            row=dict(cohort=cohort,**audit(ROOT/'data'/folder/(key+'.pdb')))
            rows.append(row)
            if row['origin_sites'] or row['bonds_over_4A']: print(row)
    with (ROOT/'results/qrnas_input_qc.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
