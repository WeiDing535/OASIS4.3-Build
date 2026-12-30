import numpy as np
from scipy.optimize import minimize
from phasebuild.validation import peptide_valid,peptide_metrics
def relax(chain):
 # Pairwise restraints on N-CA-C-O and trans peptide planes.
 x=chain.reshape(-1,3).astype(float)
 idx=np.arange(0,len(x),4);pairs=[]
 for a,b,target,sd in [(0,1,1.458,.024),(1,2,1.525,.024),(2,3,1.231,.023),(0,2,2.461,.045),(1,3,2.401,.04),(2,4,1.329,.022),(1,4,2.425,.04),(2,5,2.435,.04),(3,4,2.250,.04),(3,5,2.773,.055),(1,5,3.804,.04)]:
  y=idx if b<4 else idx[:-1]
  pairs.extend((i+a,i+b,target,1/sd**2) for i in y)
 a,b,target,w=np.array(pairs).T;a=a.astype(int);b=b.astype(int)
 prior=np.tile([.33,.21,.33,.42],len(chain))[:,None]**-2
 def f(z):
  u=z.reshape(-1,3);v=u[a]-u[b];dist=np.linalg.norm(v,axis=1)+1e-9
  err=dist-target;h=w*err
  grad=prior*(u-x)
  val=h@err+np.sum(grad*(u-x))
  dv=(h/dist)[:,None]*v
  np.add.at(grad,a,dv);np.add.at(grad,b,-dv)
  # Scalar triple products penalize nonplanar amide bonds.
  for i,j,k,l in [(1,2,4,5),(3,2,4,5)]:
   z0=idx[:-1];p,q,r,s=z0+i,z0+j,z0+k,z0+l
   A=u[p]-u[q];B=u[r]-u[q];C=u[s]-u[q]
   cr=np.cross(A,B);v=np.sum(cr*C,axis=1,keepdims=True)
   val+=12*np.sum(v*v)
   gp=12*v*np.cross(B,C);gr=12*v*np.cross(C,A);gs=12*v*cr
   grad[p]+=gp;grad[r]+=gr;grad[s]+=gs;grad[q]-=gp+gr+gs
  return .5*val,grad.ravel()
 return minimize(f,x.ravel(),jac=True,method='L-BFGS-B',options={'maxiter':140,'ftol':1e-8}).x.reshape(chain.shape)
