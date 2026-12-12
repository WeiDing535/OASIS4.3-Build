import gemmi, numpy as np,sys
from phasebuild.data import Density
from phasebuild.profile import DensityProfile
from phasebuild.trace import grow,grow_backward,find_seeds
import phasebuild.trace as tr
from multiprocessing import Pool
from pathlib import Path
d=Density('inputs/map_phases.mtz')
d.profile=DensityProfile.load('../github-insulin-v02/models/1tqw_1p9.npz')
st=gemmi.read_structure('first/sites.pdb')
st.setup_cell_images()
sites=[a.pos for c in st[0] for r in c for a in r]
def dist(p):
 return min(st.cell.find_nearest_image(gemmi.Position(*p),s).dist() for s in sites)
centers=np.array([x for x in tr.peaks(d) if 1.65<dist(x)<4.2])
tr.peaks=lambda _:centers
print(len(centers),flush=True)
def worker(seed):
 score,xyz,psi=seed
 chain=grow(d,xyz,psi,23,4,1.3)
 chain=grow_backward(d,chain,23,4,1.3,[])
 return chain
def gen(i):
 return find_seeds(d,rotations=768,refine_count=28,seed=i)[0]
with Pool(6) as pool:
 seeds=sorted(sum(pool.map(gen,range(6)),[]),key=lambda v:-v[0])
 for i,x in enumerate(pool.imap(worker,seeds[:70])):
  np.save('harvest/%03d.npy'%i,x)
  print(i,len(x),flush=True)
