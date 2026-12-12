import os
from pathlib import Path
import sys,json,gemmi
from phasebuild.data import Density
from phasebuild.model import read_backbone
from phasebuild.sequencing import read_sequences,windows,placement_scores,annotate_structure
from phasebuild.residue_profile import ResidueProfile
from phasebuild.rotamers import load_library
from phasebuild.sidechains import build_sidechains
from phasebuild.minirefmac_refine import refine
root=Path(__file__).resolve().parents[2]
g=root/'experiments/insulin-v02/inputs'
base=g
models=root/'models'
seq=read_sequences(g/'insulin-chains.fasta')
d=Density('work.mtz')
lib=load_library(models/'rotamers_1tqw_v08.json')
target=ResidueProfile.load(models/'residue_1tqw_1p9.npz')
out=Path(sys.argv[1])
out.mkdir()
model=base/'primary_model.cif'
chains=read_backbone(model,d)
rows=json.loads((base/'decisions.json').read_text())
for i,c in enumerate(chains):
 if rows[i]['accepted'] or len(c)<4:continue
 choices=[(k,b,x) for k,b,x in windows(seq,len(c)) if not any(
    a['accepted'] and a['sequence_record']==k and b<a['end'] and a['start']<=b+len(c) for a in rows)]
 if not choices:continue
 scores=placement_scores(target.scores(d,c),choices)
 order=scores.argsort()[::-1]
 if scores[order[0]]<.5*len(c) or len(order)>1 and scores[order[0]]-scores[order[1]]<1.:continue
 k,b,_=choices[order[0]]
 rows[i].update(accepted=True,sequence_record=k,start=b+1,end=b+len(c))
annotate_structure(model,out/'assigned.cif',dict(decisions=rows),seq)
s=gemmi.read_structure(str(out/'assigned.cif'))
if '--prune' in sys.argv:
 for i in reversed(range(len(rows))):
  if not rows[i]['accepted']:del s[0][i]
 rows=[a for a in rows if a['accepted']]
 for i,a in enumerate(rows):a['fragment_index']=i
if '--keep' not in sys.argv:
 build_sidechains(s,d,lib,progress=lambda _:None)
s.make_mmcif_document().write_file(str(out/'built.cif'))
(out/'assignment.json').write_text(json.dumps(rows,indent=2))
r=refine(g/'native.mtz',out/'built.cif',out/'finish',root=os.environ.get('MINIREFMAC_ROOT'),cycles=3)
print(r['statistics']['final'])
