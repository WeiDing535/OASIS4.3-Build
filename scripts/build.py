from beam import *
from phasebuild.trace import write_backbone
from phasebuild.sequencing import annotate_structure
from phasebuild.sidechains import build_sidechains
from phasebuild.minirefmac_refine import refine
import os
out=Path(sys.argv[1]);out.mkdir()
data=np.load(str(out)+'.npz')
chains=start.copy()
chains[k]=data['x'][0]
work=w
rows=[dict(fragment_index=j,length=len(chain),accepted=True,sequence_record=j,start=1,end=len(chain)) for j,chain in enumerate(chains)]
write_backbone(out/'backbone.cif',chains,work)
annotate_structure(out/'backbone.cif',out/'named.cif',dict(decisions=rows),seq)
structure=gemmi.read_structure(str(out/'named.cif'))
build_sidechains(structure,work,lib,progress=lambda _:None)
structure.make_mmcif_document().write_file(str(out/'built.cif'))
r=refine('inputs/native.mtz',out/'built.cif',out/'finish',root=os.environ['MINIREFMAC_ROOT'],cycles=5,ncyc_maxiter=20,weight_scale=.15,b_scale=2.5)
print(r['statistics']['final']['r_work'])
