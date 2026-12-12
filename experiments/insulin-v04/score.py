from search import *
def objective(x):
 arg=B@x.reshape(-1,3).T
 p=np.exp(1j*arg)*wt[:,None]
 f=p.reshape(12,-1,p.shape[1]).sum((0,2))
 amp=np.abs(f)+1e-9
 u=amp-amp.mean()
 norm=np.linalg.norm(u)
 score=u@target/norm
 grad=(target-score*u/norm)/norm
 g=B.T@(p*np.tile(grad*f.conj()/amp,12)[:,None]).imag
 return -score,g.T.ravel()
def setup(ix):
 global B,wt,target
 B=(h[ix]@R[:12]).reshape(-1,3)*2*np.pi/N
 wt=np.rint(np.cos(2*np.pi*(T[:12]@h[ix].T))).ravel()
 target=e[ix].astype(float);target-=target.mean();target/=np.linalg.norm(target)
