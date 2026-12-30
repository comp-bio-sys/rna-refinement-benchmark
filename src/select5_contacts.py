"""Conservative coordinate check for an internal fold versus an inter-chain duplex."""
from select5_coords import *
import numpy as np
from scipy.spatial import cKDTree
PAIRS={'AU':[('N6','O4'),('N1','N3')],'GC':[('O6','N4'),('N1','N3'),('N2','O2')],'GU':[('O6','N3'),('N1','O2')]}
def contacts(c):
 d,j,refs=get(c);selected=j['chain']
 if not refs:return None
 b=gemmi.cif.read_file(str(location(c))).sole_block(); st=gemmi.make_structure_from_block(b);m=st[0]
 out=[];others=[]
 for ch in m:
  if ch.name==selected:continue
  for r in ch:
   if r.entity_type!=gemmi.EntityType.Polymer:continue
   name={'GDP':'G','GTP':'G'}.get(r.name,r.name)
   items={a.name:(a.pos.x,a.pos.y,a.pos.z) for a in r if a.altloc in ['\0','A'] and a.occ>0}
   others.append((name,ch.name,str(r.seqid),list(items.items())))
 ref=refs[0]
 for i,item in enumerate(ref):
  b1,first,apos,sites=item;at=dict(sites)
  for other in ref[i+4:]+others:
   b2,second,bpos,sites=other;bt=dict(sites)
   if b1+b2 in PAIRS:pairs=PAIRS[b1+b2]
   elif b2+b1 in PAIRS:pairs=[(y,x) for x,y in PAIRS[b2+b1]]
   else:continue
   if sum(a in at and b in bt and math.dist(at[a],bt[b])<=3.6 for a,b in pairs)>=2:
    out.append((first==second,f'{first}{apos}-{second}{bpos}'))
 inside=[v for own,v in out if own];outside=[v for own,v in out if not own]
 return dict(code=c,chain=selected,copies=j['copies'],assemblies=j['assemblies'],intra_pairs=len(inside),inter_pairs=len(outside),intrachain='|'.join(inside),interchain='|'.join(outside))
if __name__=='__main__':
 res=[r for c in sorted(MOTIF) if (r:=contacts(c))]
 save(R/'fold_contacts.csv',res)
 for r in res:print(*list(r.values())[:6],r['interchain'][:62])
