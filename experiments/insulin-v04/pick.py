from pathlib import Path
import numpy as np,sys,json,gemmi
from phasebuild.model import read_backbone
from phasebuild.data import Density
from phasebuild.trace import write_backbone
from phasebuild.sequencing import read_sequences,annotate_structure
from phasebuild.rotamers import load_library
from phasebuild.sidechains import build_sidechains
from phasebuild.validation import geometry_report
source=Path(__file__).resolve().parent
models=source.parent/'github-insulin-v02/models'
d=Density('assigned-work.mtz')
seq=read_sequences(source/'insulin-chains.fasta')
chains=read_backbone('assigned/finish/model.cif',d)
records=json.load(open('assigned/assignment.json'))
pieces=[]
for k,(_,word) in enumerate(seq):
 i,j=[idx for idx,a in enumerate(records) if a['sequence_record']==k]
 options=[]
 for f in sorted(Path('.').glob(f'loop{i}-trim??.npz')):
  num=int(f.stem.split('trim')[1])
  l,r=divmod(num,10)
  data=np.load(f)
  letters=word[records[i]['end']-l:records[j]['start']+r]
  for idx,(b,x,v) in enumerate(zip(data['bridges'],data['angles'],data['scores'])):
   phi=(np.rad2deg(x[1::2])+180)%360-180
   bad=sum(a!='G' and not -175<p<-28 for a,p in zip(letters,phi))
   xyz=np.concatenate([chains[i][:-(l+1)],b[:-1],data['right']])
   assert len(xyz)==len(word)
   low=d.sample(b[1:-1,:3]).min()
   score=v-.4*bad+.18*min(low,0)-.04*(l+r)
   options.append((score,num,idx,xyz,phi,low))
 options.sort(key=lambda o:-o[0])
 for score,num,idx,xyz,phi,low in options[:4]:
  print(k,num,idx,round(score,2),phi.round(),round(low,2),flush=True)
 pieces.append((options[0][3],k,1))
if len(sys.argv)==1:sys.exit()
out=Path(sys.argv[1]);out.mkdir()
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
