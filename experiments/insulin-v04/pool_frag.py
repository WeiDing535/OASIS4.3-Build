from phasebuild.data import Density
from phasebuild.model import read_backbone
from phasebuild.residue_profile import ResidueProfile,ALPHABET
from phasebuild.sequencing import read_sequences
from phasebuild.profile import DensityProfile
from phasebuild.rotamers import load_library
from sulfur_evidence import sulfur_distances
from pathlib import Path
import gemmi,numpy as np
d=Density('inputs/map_phases.mtz')
d.profile=DensityProfile.load('../github-insulin-v02/models/1tqw_1p9.npz')
target=ResidueProfile.load('../github-insulin-v02/models/residue_1tqw_1p9.npz')
lib=load_library('../github-insulin-v02/models/rotamers_1tqw_v08.json')
seq=read_sequences('insulin-chains.fasta')
st=gemmi.read_structure('first/sites.pdb')
st.setup_cell_images()
d.cell=st.cell
sites=[list(a.pos) for c in st[0] for r in c for a in r]
def collect():
 chains={}
 for p in sorted(Path('traces').glob('*.cif')):
  for j,x in enumerate(read_backbone(p,d)): chains[p.stem+'.'+str(j)]=x
 for p in sorted(Path('harvest').glob('*.npy')): chains['h'+p.stem]=np.load(p)
 return chains
