from pathlib import Path
import gemmi as g,numpy as np
from refine import trim
def combine(paths,limit=2):
 pred=[g.read_structure(str(p)) for p in paths]
 s=pred[0].clone()
 def dist(r,q):return s.cell.find_nearest_image(r['CA'][0].pos,q['CA'][0].pos).dist()
 def assigned(r):return r.name!='UNK'
 def residues():return [r for c in s[0] for r in c]
 def occupied():return {r.seqid.num:r for r in residues() if assigned(r)}
 for j,st in enumerate(pred[1:]):
  used=occupied()
  for c in st[0]:
   idx=[i for i,r in enumerate(c) if assigned(r) and r.seqid.num not in used]
   for group in np.split(idx,np.where(np.diff(idx)>1)[0]+1):
    if len(group)<limit:continue
    start,end=map(int,group[[0,-1]])
    if c[end].seqid.num-c[start].seqid.num!=end-start:continue
    keep=[i for i in group if not any(dist(c[i],r)<2.85 for r in residues())]
    for piece in np.split(keep,np.where(np.diff(keep)>1)[0]+1):
     if len(piece)<limit:continue
     n,m=map(int,piece[[0,-1]])
     support=0
     for i,direction in [(n,-1),(m,1)]:
      for h in range(1,8):
       p=c[i].seqid.num+direction*h
       if p not in used:continue
       if dist(c[i],used[p])<=h*3.9+1.3:support+=1
       else:support-=1
       break
     if support<0 and len(piece)<5:continue
     a=g.Chain('U'+str(len(s[0])))
     for i in piece:a.add_residue(c[int(i)])
     s[0].add_chain(a);used=occupied()
 trim(s)
 return s
