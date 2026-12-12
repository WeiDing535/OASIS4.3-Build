from search import *
e=e.copy()
e[q>22]=0
H=(h@R[:12]).reshape(-1,3)
# unique rotations (first 12 operators)
W=np.rint(np.cos(2*np.pi*(T[:12]@h.T))).ravel()
idx=tuple((H*np.where(H[:,2:]<0,-1,1)).T)
def search(seed):
 rng=np.random.default_rng(seed)
 x=rng.integers(N,size=(3,3))
 best=-1
 grid=np.zeros((N,)*3,np.float32)
 spec=np.zeros((N,N,N//2+1),np.complex64)
 for it in range(36):
  grid.fill(0)
  grid[tuple(((x@R.transpose(0,2,1)+T[:,None,:]*N)%N).reshape(-1,3).astype(int).T)]=1
  F=rfftn(grid)[tuple(h.T)]
  amp=abs(F)
  cc=np.corrcoef(amp,e)[0,1]
  if cc>best:best=cc;sol=x.copy()
  v=F/np.maximum(amp,1e-5)*np.where(e>0, e**2-0.75,0)
  spec[idx]=np.tile(v,12)*W
  neg=H[:,2]<0
  spec[idx]=np.where(neg,np.conj(spec[idx]),spec[idx])
  rho=irfftn(spec)
  x=[]
  for j in range(3+(it<20)*1):
   p=np.array(np.unravel_index(rho.argmax(),rho.shape))
   x.append(p)
   u=(R@p+(T*N).astype(int))%N
   rho[tuple(((u[:,None]+offsets)%N).reshape(-1,3).T)]=-100
  x=np.array(x)
  if len(x)>3:x=x[rng.choice(len(x),3,replace=False)]
 return best,sol.tolist()
offsets=np.array([p for p in np.ndindex(5,5,5)])-2
if __name__=='__main__':
 with Pool(8) as pool:
  for i,r in enumerate(pool.imap(search,range(128))):
   print(json.dumps(r),flush=True)
