from pool_frag import *
import json
def candidates():
 rows=json.load(open('anchor/assignment.json'))
 anchors=read_backbone('anchor/finish/model.cif',d)
 work=Density('anchor-work.mtz')
 work.profile=d.profile
 used=np.concatenate(anchors)[:,1]
 results=[]
 for k,(_,word) in enumerate(seq):
  ix=max([j for j,a in enumerate(rows) if a['sequence_record']==k],key=lambda j:rows[j]['end'])
  end=rows[ix]['end']
  if end==len(word):continue
  for name,x in collect().items():
   if len(x)<4:continue
   scores=target.scores(work,x)+.5*target.scores(d,x)
   score=work.score(x)
   distances=np.array([min(d.distance(p,ca) for ca in used) for p in x[:,1]])
   for size in range(4,min(len(x),len(word)-end-1)+1):
    gap=len(word)-end-size
    for i in range(len(x)-size+1):
     y=x[i:i+size]
     if distances[i:i+size].min()<2.8:continue
     dist=d.distance(anchors[ix][-1,1],y[0,1])
     if dist>3.85*(gap+1):continue
     sc=sum(scores[j,ALPHABET.index(c)] for j,c in enumerate(word[-size:],i))
     quality=score[i:i+size].mean()
     value=sc+size*(quality-1.2)
     results.append((value,name,i,size,dist,sc,quality,y,k,len(word)-size+1))
 return sorted(results,key=lambda t:-t[0])
if __name__=='__main__':
 for a in candidates()[:18]:print(*[round(i,2) if not isinstance(i,str) else i for i in a[:7]])
