"""Read one all-atom RNA chain and write canonical coordinates, with no imputation."""
from pathlib import Path
import numpy as np
from collections import OrderedDict
back="P OP1 OP2 O5' C5' C4' O4' C3' O3' C2' O2' C1' ".split()
bases={b:back+s.split() for b,s in dict(A="N9 C8 N7 C5 C6 N6 N1 C2 N3 C4",G="N9 C8 N7 C5 C6 O6 N1 C2 N2 N3 C4",C="N1 C2 O2 N3 C4 N4 C5 C6",U="N1 C2 O2 N3 C4 O4 C5 C6").items()}
def read(path,chain='*'):
 r=OrderedDict()
 for l in Path(path).read_text(errors='replace').splitlines():
  if l.startswith('ENDMDL'):break
  if not l.startswith(('ATOM  ','HETATM')) or (chain!='*' and l[21]!=chain):continue
  if l[16] not in ' A1': continue
  b=l[17:20].strip().upper()
  if b in ('RA','RC','RG','RU'):b=b[-1]
  if b not in bases:continue
  a=l[12:16].strip().replace('*',"'")
  a={'O1P':'OP1','O2P':'OP2'}.get(a,a)
  if a not in bases[b]:continue
  k=(l[21],int(l[22:26]),l[26])
  if k not in r:r[k]=(b,{})
  if r[k][0]!=b or a in r[k][1]:raise ValueError('duplicate site')
  xyz=[float(l[i:i+8]) for i in [30,38,46]]
  r[k][1][a]=xyz
 if not r:raise ValueError('empty chain')
 return list(r.keys()),''.join(x[0] for x in r.values()),[x[1] for x in r.values()]
def write(path,seq,atoms):
 lines=[]
 for i,(b,rec) in enumerate(zip(seq,atoms),1):
  for a in bases[b]:
   if a not in rec:continue
   x,y,z=rec[a]
   lines.append(f'ATOM  {len(lines)+1:5d} {(" "+a):4s} {b:>3} A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {a[0]:>2}')
 Path(path).write_text('\n'.join(lines)+'\nTER\nEND\n')
def coords(path):
 ids,s,r=read(path)
 keys=[(i,a) for i,b in enumerate(s) for a in bases[b] if a in r[i]]
 return s,keys,np.array([r[i][a] for i,a in keys],float)
