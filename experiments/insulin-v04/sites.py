"""Locate unlabeled sulfur peaks with working anomalous differences and initial phases."""
import sys
from pathlib import Path
import numpy as np
import gemmi
folder=Path(sys.argv[1])
sad,native,phase=[gemmi.read_mtz_file(str(folder/(p+'.mtz'))) for p in ('sad','native','map_phases')]
for mtz, labels in ((sad, ['H','K','L','FreeR_flag','F','SIGF','F(+)','SIGF(+)','F(-)','SIGF(-)']),
                    (native, ['H','K','L','F','SIGF','FreeR_flag']),
                    (phase, ['H','K','L','F','SIGF','FWT','PHWT','PHIB','FOM'])):
    if mtz.column_labels()[:len(labels)] != labels:
        raise ValueError('Unexpected reflection columns')
    if mtz.spacegroup.number != native.spacegroup.number or not np.allclose(mtz.cell.parameters,native.cell.parameters):
        raise ValueError('Crystal mismatch')
if not np.array_equal(sad.array[:,:4], native.array[:,[0,1,2,5]]):
    raise ValueError('Mismatched Miller indices or free flags')
work={tuple(r[:3]):r[6]-r[8] for r in sad.array if r[3]!=0}
if any(tuple(r[:3]) not in work for r in phase.array):
    raise ValueError('Phase map contains free or unknown reflections')
phase.array[:,5]=[work.get(tuple(r[:3]),0) for r in phase.array]
phase.array[:,5]=np.nan_to_num(phase.array[:,5])*phase.array[:,8]
phase.array[:,6]=phase.array[:,7]-90
grid=phase.transform_f_phi_to_map('FWT','PHWT',sample_rate=5)
grid.normalize()
from scipy.ndimage import maximum_filter
arr=grid.array
indices=np.argwhere((arr==maximum_filter(arr,3,mode="wrap"))& (arr>4))
print(sorted(set(round(float(arr[tuple(i)]),2) for i in indices), reverse=True)[:16])
peaks=[]
st=gemmi.Structure(); st.cell=phase.cell; st.spacegroup_hm=phase.spacegroup.hm; st.setup_cell_images()
for i in sorted(indices,key=lambda i:-arr[tuple(i)]):
 pos=grid.get_position(*map(int,i))
 if all(st.cell.find_nearest_image(pos,q).dist()>1.4 for q in peaks):
  peaks.append(pos)
n=sum(line.count('C') for line in (folder.parent/'insulin-chains.fasta').read_text().splitlines() if not line.startswith('>'))
if len(peaks)<n: raise ValueError('Insufficient sulfur peaks')
with open('sites.pdb','w') as f:
 c=phase.cell
 print(f'CRYST1{c.a:9.3f}{c.b:9.3f}{c.c:9.3f}{c.alpha:7.2f}{c.beta:7.2f}{c.gamma:7.2f} {phase.spacegroup.hm:<11}',file=f)
 for i,p in enumerate(peaks[:n],1):
  x,y,z=p
  print(f'HETATM{i:5}  S   S   X{i:4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           S',file=f)
