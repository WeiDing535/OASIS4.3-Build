from pool_frag import *
from phasebuild.minirefmac_refine import refine
s=gemmi.read_structure('base.cif')
w=Density('initial.mtz')
for c in s[0]:
 weak=[i for i,r in enumerate(c) if np.mean([w.sample(np.array(list(r[a][0].pos))) for a in ('N','CA','C','O')])<1.65]
 if weak:
  start=min(weak)-2
  print(c.name,start,flush=True)
  while len(c)>start: del c[-1]
s.make_mmcif_document().write_file('omit.cif')
import os
refine('inputs/native.mtz','omit.cif','omit',root=os.environ['MINIREFMAC_ROOT'],cycles=4,ncyc_maxiter=20,weight_scale=.15,b_scale=2.5,phase_prior_mtz='inputs/map_phases.mtz')
