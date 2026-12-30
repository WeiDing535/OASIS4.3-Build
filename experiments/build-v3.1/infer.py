from network import *
import numpy as np,gemmi as g,sys,time
from scipy.spatial.transform import Rotation
from pathlib import Path
from itertools import product
step=.9
@t.no_grad()
def infer(e,nr):
 m=g.read_mtz_file(f'input/{e}/map.mtz')
 grid=m.transform_f_phi_to_map('FWT','PHWT',sample_rate=3);grid.normalize()
 O=np.array(m.cell.orth.mat);F=np.array(m.cell.frac.mat)
 extent=np.array(g.find_asu_brick(m.spacegroup).size)/24
 corners=np.array(list(product(*zip(np.zeros(3),extent))))@O.T
 points=[]
 for rot in Rotation.random(nr,random_state=77).as_matrix():
  bounds=corners@rot;side=32;core=20
  starts=np.array(list(product(*[np.arange(a-2,b+2,step*core) for a,b in zip(bounds.min(0),bounds.max(0))])))
  orig=(starts-step*6)@rot.T
  mid=(orig+rot@np.full(3,step*16))@F.T
  rad=(step*11)*np.abs(F@rot).sum(1)
  orig=orig[np.all((mid>=-rad)&(mid<=extent+rad),1)]
  tr=g.Transform();tr.mat.fromlist((rot*step).tolist())
  for j in range(0,len(orig),16):
   batch=orig[j:j+16];a=np.empty((len(batch),32,32,32),'f')
   for x,o in zip(a,batch):
    tr.vec.fromlist(o.tolist());grid.interpolate_values(x,tr)
   with t.autocast('cuda',dtype=t.bfloat16):
    pred=net(t.from_numpy(a).cuda()[:,None].contiguous(memory_format=t.channels_last_3d))
   pred=pred[:,:,6:26,6:26,6:26].permute(0,2,3,4,1)
   ind=t.where(pred[...,0]>-.45)
   v=pred[ind].float().cpu().numpy()
   idx=t.stack(ind,1).cpu().numpy()
   ca=(idx[:,1:]+6+v[:,1:4])*step@rot.T+batch[idx[:,0]]
   ok=np.all((ca@F.T>=-.005)&(ca@F.T<extent+.005),1)
   vec=v[:,4:13].reshape(-1,3,3)*step@rot.T
   points.append(np.column_stack([ca,vec.reshape(-1,9),v[:,0],v[:,13:]])[ok])
 return np.concatenate(points)
