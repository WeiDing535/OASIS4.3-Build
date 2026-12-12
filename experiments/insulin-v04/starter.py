from assembly import *
from phasebuild.loops import transformed_images
from phasebuild.trace import write_backbone
from phasebuild.sequencing import annotate_structure
from phasebuild.sidechains import build_sidechains
from phasebuild.minirefmac_refine import refine
from phasebuild.geometry import oxygen
from join_registered_flexible import repair_peptide
import json
pieces=[]
for k,b,end,x in anchors(collect()):
 if pieces and pieces[-1][1]==k and pieces[-1][2]-1+len(pieces[-1][0])==b:
  left,_,start=pieces.pop()
  dist,y,_=transformed_images(x,left[-1,1],d,5)[0]
  repaired=repair_peptide(left,y,d)
  print('join',dist,bool(repaired),np.linalg.norm(left[-1,2]-y[0,0]),flush=True)
  pieces.append((repaired[0] if repaired else np.concatenate([left,y]),k,start))
 else:pieces.append((x,k,b+1))
out=Path('anchor')
out.mkdir()
rows=[]
for k,(chain,record,start) in enumerate(pieces):
    row=dict(fragment_index=k,length=len(chain),accepted=record is not None)
    if record is not None:
        row.update(sequence_record=record,start=start,end=start+len(chain)-1)
    rows.append(row)
xyz=[p[0] for p in pieces]
write_backbone(out/'backbone.cif',xyz,d)
annotate_structure(out/'backbone.cif',out/'named.cif',dict(decisions=rows),seq)
structure=gemmi.read_structure(str(out/'named.cif'))
build_sidechains(structure,d,lib,progress=lambda _:None)
structure.make_mmcif_document().write_file(str(out/'built.cif'))
(out/'assignment.json').write_text(json.dumps(rows,indent=2,default=int))
r=refine('inputs/native.mtz',out/'built.cif',out/'finish',root=str(Path('first').resolve()),cycles=5,ncyc_maxiter=20,weight_scale=.15,b_scale=2.5,phase_prior_mtz='inputs/map_phases.mtz')
print(r['statistics']['final']['r_work'])
