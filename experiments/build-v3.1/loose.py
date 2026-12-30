import gemmi as g,numpy as np,sys
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.special import expit,log_softmax
from phasebuild.trace import write_backbone
from phasebuild.data import Density
AA='ACDEFGHIKLMNPQRSTVWY'
THREE=['ALA','CYS','ASP','GLU','PHE','GLY','HIS','ILE','LYS','LEU','MET','ASN','PRO','GLN','ARG','SER','THR','VAL','TRP','TYR']
def cluster(v,d,nr):
 xyz=v[:,:3];tree=cKDTree(xyz);w=expit(v[:,12])**3
 cnt=tree.query_ball_point(xyz,.75,return_length=True)
 used=np.zeros(len(v),bool);points=[];scores=[];conf=[]
 for i in np.argsort(-cnt*w):
  if used[i] or cnt[i]<nr:continue
  idx=tree.query_ball_point(xyz[i],1.1)
  a=np.average(v[idx],axis=0,weights=w[idx])
  idx=tree.query_ball_point(a[:3],1.05)
  a=np.average(v[idx],axis=0,weights=w[idx]);c=w[idx].sum()/nr
  if c<.12:continue
  used[tree.query_ball_point(a[:3],2.35)]=True
  points.append(a[:3]+np.vstack([a[3:6],[0,0,0],a[6:9],a[9:12]]))
  scores.append(a[13:]);conf.append(c)
 return np.array(points),np.array(scores),np.array(conf)
def graph(x,q,c,d):
 O=np.array(d.cell.orth.mat);F=np.array(d.cell.frac.mat)
 ops=[np.array(op.float_seitz()) for op in d.sg.operations()]
 R=np.array([O@op[:3,:3]@F for op in ops]);T=np.array([O@op[:3,3] for op in ops])
 def neighbors(x,dist):
  a=x[:,1]@F.T
  t=cKDTree(a%1,boxsize=1)
  for k,(r,b) in enumerate(zip(R,T)):
   y=x@r.T+b
   f=y[:,1]@F.T
   D=t.sparse_distance_matrix(cKDTree(f%1,boxsize=1),dist*np.linalg.norm(F,2),output_type='coo_matrix')
   i,j=D.row,D.col
   shift=np.rint(a[i]-f[j])@O.T
   z=y[j]+shift[:,None]
   l=np.linalg.norm(x[i,1]-z[:,1],axis=1)
   for h in np.where((i!=j)&(l<dist))[0]:yield i[h],j[h],l[h],z[h],r,b+shift[h]
 dup=[set() for _ in x]
 for i,j,*_ in neighbors(x,2.45):dup[i].add(j)
 use=[];ban=set()
 for i in np.argsort(-c):
  if i not in ban:use.append(i);ban.update(dup[i])
 x=x[use];q=q[use];c=c[use]
 edges=[]
 for i,j,l,z,r,b in neighbors(x,4.55):
  if l<3.1:continue
  N,A,C,D=x[i];E,B,G,H=z
  ideal=1.329
  norm=np.linalg.norm
  # peptide plane and trans geometry
  penalty=((l-3.81)/.30)**2+((norm(C-E)-ideal)/.44)**2+((norm(A-E)-2.44)/.4)**2+((norm(C-B)-2.43)/.4)**2+((norm(D-E)-2.25)/.55)**2+((norm(D-B)-2.76)/.65)**2
  if penalty<30:edges.append((penalty-1.1*min(c[i],c[j]),i,j,r,b))
 after={};before={}
 for val,i,j,r,b in sorted(edges,key=lambda v:v[0]):
  if i in after or j in before:continue
  t=j
  while t in after:t=after[t][0]
  if t==i:continue
  after[i]=(j,r,b);before[j]=i
 chains=[]
 for i in range(len(x)):
  if i in before:continue
  r=np.eye(3);b=np.zeros(3);xx=[];qq=[];cc=[]
  while True:
   xx.append(x[i]@r.T+b);qq.append(q[i]);cc.append(c[i])
   if i not in after:break
   i,rot,t=after[i];b=r@t+b;r=r@rot
  if len(xx)>=3:chains.append((np.array(xx),np.array(qq),np.array(cc)))
 return sorted(chains,key=lambda a:-len(a[0]))
def register(chains,seq):
 codes=np.array([AA.index(v) for v in seq])
 freq=np.bincount(codes,minlength=20)+2;freq=freq/freq.sum()
 calls={};taken=set();proposals=[]
 for k,(x,q,c) in enumerate(chains):
  n=len(x)
  if n<5 or n>len(seq):continue
  z=log_softmax(q*.8,1)-np.log(freq)
  z-=np.log(np.exp(z)@freq)[:,None]
  scores=z[np.arange(n),np.lib.stride_tricks.sliding_window_view(codes,n)].clip(-5,4).sum(-1)
  r=scores.argsort()[::-1]
  gap=scores[r[0]]-(scores[r[1]] if len(r)>1 else 0)
  if scores[r[0]]>=np.log(len(seq))+1 and gap>=1.7:proposals.append((gap,k,r[0],n))
 for _,k,j,n in sorted(proposals,reverse=True):
  if taken.intersection(range(j,j+n)):continue
  calls[k]=j;taken.update(range(j,j+n))
 return calls
def build(e,votes,out,nr):
 d=Density(f'input/{e}/map.mtz')
 seq=Path(f'input/{e}/seq.fa').read_text().splitlines()[1]
 v=np.load(votes/(e+'.npy'))
 x,q,c=cluster(v,d,nr)
 chains=graph(x,q,c,d)
 out=out/e/'seq';out.mkdir(parents=True,exist_ok=True)
 write_backbone(out/'backbone.cif',[x for x,q,c in chains],d)
 s=g.read_structure(str(out/'backbone.cif'))
 calls=register(chains,seq)
 for k,j in calls.items():
  for i,r in enumerate(s[0][k]):
   r.name=THREE[AA.index(seq[j+i])];r.seqid=g.SeqId(j+i+1,' ')
 s.make_mmcif_document().write_file(str(out/'model.cif'))
 np.savez(out/'frags.npz',**{f'x{i}':x for i,(x,q,c) in enumerate(chains)},**{f'q{i}':q for i,(x,q,c) in enumerate(chains)})
 print(e,len(x),len(chains),sum(len(z[0]) for z in chains),len(calls),flush=True)
