from score import *
def restrained(x):
 value,grad=objective(x)
 delta=(x.reshape(2,3,3)[0]-x.reshape(2,3,3)[1])
 dist=np.linalg.norm(delta,axis=1)
 err=dist-2.04*N/m.cell.a
 force=.1*err[:,None]*delta/dist[:,None]
 return value+.05*(err@err),grad+np.vstack([force,-force]).ravel()
_,coords=max(map(json.loads,open('sol')))
setup(q<38)
res=minimize(restrained,np.ravel(coords),jac=True,method='L-BFGS-B')
print(json.dumps([-res.fun,res.x.reshape(-1,3).tolist()]))
