from phasebuild.data import Density
from phasebuild.model import read_backbone
from phasebuild.residue_profile import ResidueProfile,ALPHABET
from phasebuild.sequencing import read_sequences
from phasebuild.profile import DensityProfile
from phasebuild.rotamers import load_library
from pathlib import Path
import gemmi,numpy as np
d=Density('inputs/map_phases.mtz')
d.profile=DensityProfile.load('models/1tqw_1p9.npz')
target=ResidueProfile.load('models/residue_1tqw_1p9.npz')
lib=load_library('models/rotamers_1tqw_v08.json')
seq=read_sequences('insulin-chains.fasta')
