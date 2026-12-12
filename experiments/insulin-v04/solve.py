from score import *
def solve(k):
 x=np.array(lines[k][1],float)
 for limit in (16,20):
  setup(q<limit)
  res=minimize(objective,x.ravel(),jac=True,method='L-BFGS-B')
  x=res.x.reshape(-1,3)
 return [-res.fun,x.tolist()]
def split(k):
 center=np.array(top[k//12][1])
 vec=np.random.default_rng(k).normal(size=center.shape)
 vec/=np.linalg.norm(vec,axis=1)[:,None]
 x=np.vstack([center-vec,center+vec])
 for limit in (21,25,29,33,38):
  setup(q<limit)
  res=minimize(objective,x.ravel(),jac=True,method='L-BFGS-B',options={'maxiter':28})
  x=res.x
 return [-res.fun,x.reshape(-1,3).tolist()]
if __name__=='__main__':
 lines=sorted(map(json.loads,open('centerhits')),reverse=True)
 with Pool(8) as pool: top=sorted(pool.map(solve,range(len(lines))),reverse=True)
 json.dump(top,open('top.json','w'))
 with Pool(8) as pool:
  for r in pool.imap_unordered(split,range(60)):print(json.dumps(r),flush=True)
