import sys
from pathlib import Path
import gemmi as g
from refine import trim
def grow(s,aux):
 used={r.seqid.num:r for c in s[0] for r in c if r.name!='UNK'}
 def dist(a,b):return s.cell.find_nearest_image(a['CA'][0].pos,b['CA'][0].pos).dist()
 for c in aux[0]:
  if len(c)<9:continue
  for direction in [1,-1]:
   rr=list(c)[::direction];n=0
   while n<len(rr) and rr[n].name!='UNK' and rr[n].seqid.num not in used:n+=1
   if n<2 or n>10 or n+5>len(rr):continue
   if any(rr[i].seqid.num!=rr[0].seqid.num+i*direction for i in range(n+5)):continue
   if sum(r.seqid.num in used and dist(used[r.seqid.num],r)<1.35 for r in rr[n:n+5])<4:continue
   if any(dist(r,q)<2.85 for r in rr[:n] for h in s[0] for q in h):continue
   new=g.Chain('T'+str(len(s[0])))
   for idx,r in enumerate(rr[:n][::direction]):
    copy=r.clone();copy.name="UNK";copy.seqid=g.SeqId(1001+idx," ");new.add_residue(copy);used[r.seqid.num]=r
   s[0].add_chain(new)
 return s
