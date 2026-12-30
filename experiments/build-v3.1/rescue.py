from pathlib import Path
import gemmi as g,numpy as np,sys
from scipy.special import log_softmax,logsumexp
AA='ACDEFGHIKLMNPQRSTVWY'
def rescue(root,e):
 s=g.read_structure(str(root/'fit9000'/e/'seq/model.cif'))
 seq=(root/'input'/e/'seq.fa').read_text().splitlines()[1]
 z=np.load(root/'fit9000'/e/'seq/logits.npz')
 bg=np.array([8.3,1.4,5.5,6.7,3.9,7.2,2.3,5.8,5.9,9.6,2.4,4.1,4.7,3.9,5.5,6.6,5.3,6.9,1.1,2.9])
 used={r.seqid.num-1:r['CA'][0].pos for c in s[0] for r in c if r.name!='UNK'}
 candidates=[]
 for k,c in enumerate(s[0]):
  if any(r.name!='UNK' for r in c):continue
  a=(log_softmax(z[str(k)],1)-np.log(bg/bg.sum()))[:,[AA.index(x) for x in seq]].clip(-4,4)
  n=len(c);opts=[]
  for j in range(len(seq)-n+1):
   if any(p in used for p in range(j,j+n)):continue
   score=sum(a[i,j+i] for i in range(n));edges=[]
   for p,d in [(j,-1),(j+n-1,1)]:
    for h in range(1,9):
     if p+d*h in used:
      dist=s.cell.find_nearest_image(c[p-j]['CA'][0].pos,used[p+d*h]).dist()
      edges.append((h,round(dist,2)))
      if dist>3.85*h+1.2 or (h==1 and dist<2.8):score=-100
      break
   if score>-100:opts.append((round(float(score),3),j,edges))
  opts.sort(reverse=True)
  if not opts:continue
  best,j,edges=opts[0]
  if len(edges)!=2 or best<4 or best-logsumexp([0]+[x[0] for x in opts[1:]])<3:continue
  candidates.append((best,k,j))
 for score,k,j in sorted(candidates,reverse=True):
  c=s[0][k]
  if any(p in used for p in range(j,j+len(c))):continue
  for i,r in enumerate(c):
   r.name=g.expand_one_letter_sequence(seq[j+i],g.ResidueKind.AA)[0]
   r.seqid=g.SeqId(j+i+1,' ');used[j+i]=r['CA'][0].pos
  print(e,k,j+1,len(c),score)
 return s
