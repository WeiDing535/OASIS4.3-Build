from tail_candidates import *
from phasebuild.trace import write_backbone
from phasebuild.sequencing import annotate_structure
import sys
rows=json.load(open('anchor/assignment.json'))
chains=read_backbone('anchor/finish/model.cif',d)
rank=int(sys.argv[1])
value,name,i,size,dist,sc,quality,y,k,start=candidates()[rank]
print(name,i,size,value,dist)
rows.append(dict(fragment_index=len(rows),length=size,accepted=True,sequence_record=k,start=start,end=start+size-1))
out=Path(sys.argv[2])/'assigned'
(out/'finish').mkdir(parents=True)
write_backbone(out/'backbone.cif',chains+[y],d)
annotate_structure(out/'backbone.cif',out/'finish/model.cif',dict(decisions=rows),seq)
(out/'assignment.json').write_text(json.dumps(rows,indent=2))
