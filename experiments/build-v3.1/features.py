import numpy as np,gemmi as g
from phasebuild.profile import frames
from pathlib import Path
def feature(grid,x):
 cen,axes=frames(x)
 tr=g.Transform()
 offset=np.array([-.8,-1.1,-1.7])-3.85
 data=np.empty((len(x),12,12,12),'f')
 for a,b,out in zip(cen,axes,data):
  tr.mat.fromlist((.7*b).tolist());tr.vec.fromlist((a+b@offset).tolist())
  grid.interpolate_values(out,tr)
 return data
