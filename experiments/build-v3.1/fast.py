from denoise import model,t
import numpy as np,gemmi as g
from itertools import product
def load(path):
 net=model();net.load_state_dict(t.load(path,weights_only=True));net.eval()
 return net
@t.no_grad()
def predict(m,net,repeat=1):
 grid=m.transform_f_phi_to_map('FWT','PHWT',sample_rate=3)
 grid.normalize();x=t.from_numpy(grid.array.copy()).cuda()
 shape=np.array(x.shape);sums=t.zeros_like(x);count=t.zeros_like(x)
 for i in range(repeat):
  steps=np.ceil(shape/20).astype(int)
  starts=np.array(list(product(*[np.floor((np.arange(n)+i/repeat)*l/n).astype(int) for n,l in zip(steps,shape)])))
  extent=np.array(g.find_asu_brick(m.spacegroup).size)/24
  if np.prod(shape)>1.5e6:starts=starts[(starts<=extent*shape+3).all(1)]
  batch=t.arange(-6,26,device='cuda');n=t.tensor(shape,device='cuda')
  for j in range(0,len(starts),32):
   pt=t.tensor(starts[j:j+32],device='cuda')
   a,b,c=((pt[:,:,None]+batch)%n[None,:,None]).unbind(1)
   idx=(a[:,:,None,None],b[:,None,:,None],c[:,None,None,:])
   patch=x[idx][:,None]
   if i%2:patch=patch.flip(2)
   with t.autocast('cuda',dtype=t.bfloat16):p=net(patch.contiguous(memory_format=t.channels_last_3d))[:,0]
   if i%2:p=p.flip(1)
   ii=(a[:,6:-6,None,None],b[:,None,6:-6,None],c[:,None,None,6:-6])
   z=p[:,6:-6,6:-6,6:-6]
   sums.index_put_(ii,z,accumulate=True);count.index_put_(ii,t.ones_like(z),accumulate=True)
 grid.array[:]=(sums/count.clamp(min=1)).cpu().numpy()
 grid.symmetrize_sum()
 if np.prod(shape)>1.5e6:
  weights=grid.clone();weights.array[:]=(count>0).cpu().numpy();weights.symmetrize_sum();assert weights.array.min()>0;grid.array[:]/=weights.array
 a=m.array;h=a[:,:3].astype('i')
 v=g.transform_map_to_f_phi(grid).get_value_by_hkl(h)
 assert np.isfinite(v).all()
 return v
def clean(m,net,rep=1):
 a=m.array;v=predict(m,net,rep)
 mask=~m.spacegroup.operations().centric_flag_array(a[:,:3].astype('i')).astype(bool)
 u=a[:,3]*np.exp(1j*np.deg2rad(a[:,4]))
 out=u.copy()
 for idx in np.array_split(m.make_1_d2_array().argsort(),18):
  r=np.sqrt(np.mean(abs(u[idx])**2));b=u[idx]/r;w=v[idx]/np.sqrt(np.mean(abs(v[idx])**2))
  out[idx]=w+.23*b/np.maximum(.25,abs(b)**2)
 a[mask,4]=np.angle(out[mask],deg=True)
 return m
