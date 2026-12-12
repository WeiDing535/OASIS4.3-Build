import os
from pathlib import Path
from phasebuild.minirefmac_refine import refine
import sys
g=Path(__file__).resolve().parents[2]/'experiments/insulin-v02/inputs'
r=refine(g/'native.mtz',sys.argv[1],Path(sys.argv[2])/'finish',root=os.environ.get('MINIREFMAC_ROOT'),cycles=5,ncyc_maxiter=20,weight_scale=float(sys.argv[3]),b_scale=2.5)
print(r['statistics']['final'])
