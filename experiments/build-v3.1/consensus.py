from pathlib import Path
from collections import defaultdict
import gemmi as g,numpy as np
from refine import points,relax
from phasebuild.trace import write_backbone
from phasebuild.data import Density
def consensus(files,seq,mtz,dest,minvotes=2):
 sg=g.read_structure(str(files[0]))
 O=np.array(sg.cell.orth.mat);F=np.array(sg.cell.frac.mat)
 mat=np.stack([op.float_seitz() for op in sg.find_spacegroup().operations()])
 R=O@mat[:,:3,:3]@F;T=mat[:,:3,3]@O.T
 def near(x,target):
  y=x[None]@R.transpose(0,2,1)+T[:,None]
  y+=((np.rint((target-y[:,1])@F.T))@O.T)[:,None]
  return y[np.argmin(np.linalg.norm(y[:,1]-target,axis=1))]
 data=defaultdict(list)
 for path in files:
  st=g.read_structure(str(path))
  for c in st[0]:
   for r,x in zip(c,points(c)):
    if r.name!='UNK':data[r.seqid.num].append(x)
 candidates=[]
 for i,arr in data.items():
  if len(arr)<minvotes:continue
  x=np.stack([near(a,arr[0][1]) for a in arr])
  xyz=x[:,1];d=np.linalg.norm(xyz[:,None]-xyz,axis=-1)
  group=d[np.argmax(np.sum(np.exp(-d*d),axis=1))]<1.35
  n=group.sum()
  if n<minvotes:continue
  center=x[group].mean(0)
  candidates.append((n,i,center))
 chosen={}
 for n,i,x in sorted(candidates,key=lambda z:-z[0]):
  if any(sg.cell.find_nearest_image(g.Position(*x[1]),g.Position(*q[1])).dist()<2.95 for q in chosen.values()):continue
  chosen[i]=x
 chains=[];labels=[]
 for i,x in sorted(chosen.items()):
  if chains and labels[-1][-1]+1==i:
   y=chains[-1][-1];x=near(x,y[1])
   if 3.15<np.linalg.norm(y[1]-x[1])<4.45 and .6<np.linalg.norm(y[2]-x[0])<2.25:
    chains[-1].append(x);labels[-1].append(i);continue
  chains.append([x]);labels.append([i])
 chains=[relax(np.array(c)) if len(c)>1 else c for c in chains]
 write_backbone(dest,chains,Density(str(mtz)))
 s=g.read_structure(str(dest))
 for c,ids in zip(s[0],labels):
  for r,i in zip(c,ids):
   r.seqid=g.SeqId(i,' ');r.name=g.expand_one_letter_sequence(seq[i-1],g.ResidueKind.AA)[0]
 s.make_mmcif_document().write_file(str(dest))
