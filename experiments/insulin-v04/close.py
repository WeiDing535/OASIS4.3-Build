from pathlib import Path
import sys,json
import numpy as np
from scipy.optimize import least_squares
from phasebuild.loops import kinematic_bridge, transformed_images
from phasebuild.geometry import CONFORMATIONS
from phasebuild.data import Density
from phasebuild.model import read_backbone
from phasebuild.validation import peptide_metrics,peptide_valid
from phasebuild.profile import DensityProfile
from phasebuild.residue_profile import ResidueProfile,ALPHABET
root=(Path(__file__).resolve().parents[1]/'github-insulin-v02')
models=root/'models'
density=Density('assigned-work.mtz')
support=Density(Path(__file__).resolve().parent/'inputs/map_phases.mtz')
density.profile=DensityProfile.load(models/'1tqw_1p9.npz')
target=ResidueProfile.load(models/'residue_1tqw_1p9.npz')
chains=read_backbone('assigned/finish/model.cif',density)
rows=json.loads(Path('assigned/assignment.json').read_text())
i,j=map(int,sys.argv[1:3])
from phasebuild.sequencing import read_sequences
letter=read_sequences(Path(__file__).with_name('insulin-chains.fasta'))[rows[i]['sequence_record']][1]
trim=int(sys.argv[3]) if len(sys.argv)>3 else 0
lt,rt=divmod(trim,10)
chains[i]=chains[i][:len(chains[i])-lt]
rows[i]['end']-=lt
chains[j]=chains[j][rt:]
rows[j]['start']+=rt
left=chains[i]
gap=rows[j]['start']-rows[i]['end']-1
seq=letter[rows[i]['end']:rows[j]['start']-1]
assert gap==len(seq)
rng=np.random.default_rng(602)
images=transformed_images(chains[j],left[-1,1],density,24)
if not images: sys.exit(0)
distance,right,op=images[0]
def residual(x,weight):
    bridge=kinematic_bridge(left[-1],x)
    xyz=bridge[1:-1]
    end=(bridge[-1,:3]-right[0,:3]).ravel()
    if not weight:
        return np.r_[end*2,(x-x0)*.55]
    return np.r_[end*6,(x-x0)*.8, (np.maximum(2.4-density.sample(xyz),0)*weight).ravel(),
                 (np.maximum(1.5-support.sample(xyz),0)*weight*.6).ravel()]
results=[]
for n in range(40):
    torsions=[]
    for aa in seq+letter[rows[j]['start']-1]:
        phi,psi=CONFORMATIONS[rng.integers(len(CONFORMATIONS))]
        torsions.extend([psi+rng.normal(0,25),rng.uniform(45,120) if aa=='G' and rng.random()<.6 else phi+rng.normal(0,20)])
    x=np.deg2rad(torsions)
    if n<5:
        x=np.deg2rad(np.tile([-43.,-64.],len(x)//2))
        x[0]=np.deg2rad([-45,130,0,60,-20][n])
    x0=x.copy()
    for weight in (0,1):
        fit=least_squares(residual,x,args=(weight,),diff_step=1e-4,max_nfev=48,ftol=1e-4)
        x=fit.x
        if np.linalg.norm(residual(x,0)[:9])>1.8:break
    bridge=kinematic_bridge(left[-1],x)
    missing=bridge[1:-1]
    bridge[-1]=right[0]
    if not all(peptide_valid(peptide_metrics(a,b)) for a,b in zip(bridge,bridge[1:])):continue
    profile=density.score(missing)
    raw=density.sample(missing)
    prior=support.sample(missing)
    score=float(-.12*np.mean((x-x0)**2)+profile.mean()+.2*raw.mean()+.1*prior.mean())
    results.append((score,bridge,x,profile,raw,prior))
results.sort(key=lambda x:-x[0])
print(i,j,seq,len(results))
if results:
    score,bridge,angles,profile,raw,prior=results[0]
    print(score,profile,raw,prior,np.rad2deg(angles)%360)
    np.savez(('loop%d-trim%d.npz'%(i,trim)) if trim else ('loop%d.npz'%i),bridges=np.array([r[1] for r in results]),right=right,scores=np.array([r[0] for r in results]),angles=np.array([r[2] for r in results]))
