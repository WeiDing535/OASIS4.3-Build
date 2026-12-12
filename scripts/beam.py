from pool_frag import *
from scipy.spatial import cKDTree
import sys
w=Density('work.mtz')
w.profile=d.profile
start=read_backbone('omit/model.cif',w)
k=next(i for i,c in enumerate(start) if len(c)<len(seq[i][1]))
word=seq[k][1]
L=d.cell.a
xyz=np.concatenate([x if i!=k else x[:-1] for i,x in enumerate(start)]).reshape(-1,3)
tree=cKDTree(np.concatenate([xyz@(np.array(o.rot)/24).T+np.array(o.tran)*L/24 for o in d.sg.operations()])%L,boxsize=L)
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def place(a,b,c,length,theta,tau):
 u=unit(c-b); n=unit(np.cross(b-a,u)); v=np.cross(n,u)
 t=np.deg2rad(theta); p=np.deg2rad(tau).reshape(-1,1)
 return c+length*(-np.cos(t)*u+np.sin(t)*(np.cos(p)*v+np.sin(p)*n))
def cb(n,a,c):
 b=a-n;v=c-a
 return a-.58273431*np.cross(b,v)+.56802827*b-.54067466*v
def search(seed,count):
 rng=np.random.default_rng(seed)
 states=start[k][None];scores=np.zeros(1)
 for j in range(len(start[k]),len(word)):
  num=max(144,18000//len(states))
  idx=np.repeat(np.arange(len(states)),num)
  n,a,c=states[idx,-1,:3].transpose(1,0,2)
  aa=word[j]
  psi=rng.choice([-45,-20,10,120,140,160],len(idx))+rng.normal(0,13,len(idx))
  if word[j-1]=='G':psi=rng.uniform(-180,180,len(idx))
  phi=rng.choice([-65,-85,-115,-140] if aa!='G' else [65,90,110,-75,-120],len(idx))+rng.normal(0,12,len(idx))
  if aa=='P':phi=rng.normal(-65,8,len(idx))
  o=place(n,a,c,1.231,120.8,psi+180)
  nn=place(n,a,c,1.329,116.2,psi)
  ca=place(a,c,nn,1.458,121.7,rng.normal(180,4,len(idx)))
  cc=place(c,nn,ca,1.525,111.2,phi)
  atoms=np.stack([o,nn,ca,cc,cb(nn,ca,cc)],axis=1)
  m=4 if aa=='G' else 5
  raw=.68*w.sample(atoms[:,:m])+.32*d.sample(atoms[:,:m])
  val=np.minimum(raw,3.8).mean(1)+.22*np.minimum(raw.min(1),1.)
  val-=np.maximum(2.6-tree.query(atoms[:,:m]%L)[0],0).sum(1)*3
  for t in range(len(start[k])-1,j-1):
   val-=np.maximum(3.3-np.linalg.norm(ca-states[idx,t,1],axis=1),0)*3
  rank=val+scores[idx]
  ids=np.argsort(-rank)[:6000]
  res=np.stack([nn[ids],ca[ids],cc[ids],cc[ids]],1)
  prev=states[idx[ids],-1].copy();prev[:,3]=o[ids]
  rank=rank[ids]+.72*w.score(prev)+.3*d.score(prev)+.19*target.scores(w,res)[:,ALPHABET.index(aa)]
  key=np.round(np.stack([ca[ids],cc[ids]],1).reshape(-1,6)/.85).astype(int)
  top=[]; seen=set(); per={}
  for t in np.argsort(-rank):
   code=tuple(key[t]); zone=tuple(key[t,:3]//2)
   if code in seen or per.get(zone,0)>=12:continue
   seen.add(code);per[zone]=per.get(zone,0)+1;top.append(t)
   if len(top)>=count:break
  scores=rank[top]
  states=np.concatenate([states[idx[ids[top]],:-1],prev[top,None],res[top,None]],axis=1)
  print(j+1,aa,round(scores[0],2),states[0,-1,1].round(1),flush=True)
 n,a,c=states[:,-1,:3].transpose(1,0,2)
 oo=np.stack([place(n,a,c,1.231,120.8,t) for t in range(0,360,10)],1)
 states[:,-1,3]=oo[np.arange(len(states)),w.sample(oo).argmax(1)]
 np.savez('beam%d.npz'%seed,x=states,s=scores)
if __name__=='__main__':search(int(sys.argv[1]),int(sys.argv[2]))
