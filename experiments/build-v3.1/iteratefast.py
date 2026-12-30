from fast import *
def restore(m,net,iterations=3,alpha=.25):
 a=m.array
 keep=~m.spacegroup.operations().centric_flag_array(a[:,:3].astype('i')).astype(bool)
 orig=a[:,3]*np.exp(1j*np.deg2rad(a[:,4]));ph=orig.copy()
 bins=np.array_split(m.make_1_d2_array().argsort(),18)
 for i in range(iterations):
  v=predict(m,net,1)
  for idx in bins:
   u=orig[idx]/np.sqrt(np.mean(abs(orig[idx])**2))
   w=v[idx]/np.sqrt(np.mean(abs(v[idx])**2))
   ph[idx]=w+alpha*u/np.maximum(.25,abs(u)**2)
  a[keep,4]=np.angle(ph[keep],deg=True)
 return m
