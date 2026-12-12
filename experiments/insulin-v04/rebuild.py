from pathlib import Path
import sys,gemmi
from phasebuild.data import Density
from phasebuild.sidechains import build_sidechains
from phasebuild.rotamers import load_library
lib=load_library((Path(__file__).resolve().parents[1]/'github-insulin-v02')/'models/rotamers_1tqw_v08.json')
model=gemmi.read_structure(sys.argv[1])
density=Density(sys.argv[2])
build_sidechains(model,density,lib,progress=lambda _:None)
model.make_mmcif_document().write_file(sys.argv[3])
