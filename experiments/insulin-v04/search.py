import gemmi,numpy as np
from scipy.fft import rfftn,irfftn
from scipy.optimize import minimize
from multiprocessing import Pool
import json
m=gemmi.read_mtz_file('sad.mtz')
n=sum(l.count('C') for l in open('insulin-chains.fasta') if not l.startswith('>'))
a=m.array
a=a[(a[:,3]!=0)&np.isfinite(a[:,6:]).all(1)&(a[:,6]!=a[:,8])]
h=a[:,:3].astype(int)
d=np.abs(a[:,6]-a[:,8])
s=np.hypot(a[:,7],a[:,9])
q=np.linalg.norm(h,axis=1)
for ids in np.array_split(q.argsort(),14):
 d[ids]/=np.sqrt(np.mean(d[ids]**2))
e=np.minimum(d,3.5)
ops=list(m.spacegroup.operations())
R=np.array([o.rot for o in ops])//24
T=np.array([o.tran for o in ops])/24
N=80
if m.spacegroup.hm != 'I 21 3' or n != 6 or not np.all(h.sum(1)%2==0):
 raise ValueError('This protocol expects I 21 3, three disulfides and allowed HKLs')
