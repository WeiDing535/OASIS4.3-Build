from pathlib import Path
import sys,json,gemmi,numpy as np
from phasebuild.data import Density
from phasebuild.model import read_backbone
from phasebuild.trace import write_backbone
from phasebuild.sequencing import read_sequences,annotate_structure
from phasebuild.rotamers import load_library
from phasebuild.sidechains import build_sidechains
from phasebuild.loops import transformed_images
from phasebuild.validation import geometry_report
root=Path(__file__).resolve().parents[2]
g=root/'experiments/insulin-v02/inputs'
models=root/'models'
seq=read_sequences(g/'insulin-chains.fasta')
d=Density('assigned-work.mtz')
out=Path(sys.argv[1])
out.mkdir()
chains=read_backbone('assigned/finish/model.cif',d)
first=np.load('loop1.npz')
def select(z,word):
    def violation(angles):
        phi=(np.rad2deg(angles[1::2])+180)%360-180
        return sum(1 for a,b in zip(phi,word) if b!='G' and a>0)
    for i,(bridge,angles) in enumerate(zip(z['bridges'],z['angles'])):
        if violation(angles)==0 and d.sample(bridge[1:-1,:3]).min()>.2:
            print('selected',i,flush=True)
            return bridge
    raise ValueError('No supported geometry')
bridge=select(first,'HLCG')
b=np.concatenate([chains[1][:-1],bridge[:-1],first['right']])
pieces=[(chains[5],0,1),(b,1,1),(chains[2],1,24),(chains[3],None,None)]
if len(sys.argv)>2:
    trim=int(sys.argv[2])
    second=np.load(f'loop0-trim{trim}.npz')
    turn=select(second,seq[1][1][19:])
    tail=np.concatenate([turn[:-1],second['right']])
    original=chains[0][-2]
    # Bring the second closure into the symmetry image of the first closure.
    from scipy.spatial.transform import Rotation
    a=chains[0].reshape(-1,3)
    y=first['right'].reshape(-1,3)
    rotation,_=Rotation.align_vectors(y-y.mean(0),a-a.mean(0))
    tail=rotation.apply(tail.reshape(-1,3)-a.mean(0)).reshape(tail.shape)+y.mean(0)
    pieces=[(chains[5],0,1),(np.concatenate([b[:-2],tail]),1,1)]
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
lib=load_library(models/'rotamers_1tqw_v08.json')
build_sidechains(structure,d,lib,progress=lambda _:None)
structure.make_mmcif_document().write_file(str(out/'built.cif'))
(out/'report.json').write_text(json.dumps(dict(decisions=rows,geometry=geometry_report(xyz,d)),indent=2))
