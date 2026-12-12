from score import *
mtz=gemmi.read_mtz_file('inputs/map_phases.mtz')
data={tuple(r[:3]):r for r in mtz.array}
phi=np.deg2rad([data[tuple(k)][7] for k in h])
obs=(a[:,6]-a[:,8])
fom=np.array([data[tuple(k)][8] for k in h])
B=(h@R[:12]).reshape(-1,3)*2*np.pi/N
wt=np.rint(np.cos(2*np.pi*(T[:12]@h.T))).ravel()
def fun(y):
 x=y[:18].reshape(-1,3)
 damp=np.exp(-np.tile((q/m.cell.a)**2,12)[:,None]*y[18:]*.25)
 p=np.exp(1j*(B@x.T-np.tile(phi,12)[:,None]))*wt[:,None]*damp
 pred=-p.imag.reshape(12,-1,6).sum((0,2))
 scale=(obs@pred)/(pred@pred)
 delta=(obs-scale*pred)/np.maximum(s,8)
 return np.r_[delta, (np.linalg.norm(x[:3]-x[3:],axis=1)*m.cell.a/N-2.04)*40, (y[18:]-25)*.3]
from scipy.optimize import least_squares
_,x=max(map(json.loads,open('sol')))
res=least_squares(fun,np.r_[np.ravel(x),np.ones(6)*25],max_nfev=12)
print(json.dumps([1,res.x[:18].reshape(-1,3).tolist()]))
