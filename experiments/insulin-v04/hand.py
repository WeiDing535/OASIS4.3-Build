import gemmi,numpy as np,shutil
from pathlib import Path
def skew(tag):
 m=gemmi.read_mtz_file(tag+'/03_dm/map_phases.mtz')
 g=m.transform_f_phi_to_map('FWT','PHWT',sample_rate=3)
 g.normalize()
 return float(np.mean(g.array**3))
scores={h:skew(h) for h in ('plus','minus')}
tag=max(scores,key=scores.get)
print(scores,tag)
Path('inputs').mkdir()
for p in ['sad.mtz',tag+'/01_inputs/native.mtz',tag+'/03_dm/map_phases.mtz']:
 shutil.copy(p,'inputs')
