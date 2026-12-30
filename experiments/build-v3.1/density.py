import gemmi as g,numpy as np
def modify(m,n=6):
 a=m.array;h=a[:,:3].astype('i')
 keep=~m.spacegroup.operations().centric_flag_array(h).astype(bool)
 start=np.deg2rad(a[:,4]);phase=start.copy()
 for i in range(n):
  grid=m.transform_f_phi_to_map('FWT','PHWT',sample_rate=3)
  x=grid.array
  sig=x.std();x/=sig
  # positive density projection with moderate suppression of noise
  x[:]=np.maximum(0,x-.2)
  z=g.transform_map_to_f_phi(grid).get_value_by_hkl(h)*sig
  c=np.median(abs(z)/np.maximum(a[:,3],.01))
  residual=z/c-.5*a[:,3]*np.exp(1j*phase)
  w=a[:,3]/(np.median(a[:,3])**2+.30*a[:,3]**2)
  ph=np.angle(np.exp(1j*start)+1.2*w*residual)
  phase[keep]=ph[keep]
  a[:,4]=np.rad2deg(phase)
 return m
