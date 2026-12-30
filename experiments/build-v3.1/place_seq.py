from assemble import *
from classify import classifier,t
from features import feature
from geom import relax
from phasebuild.validation import geometry_report
import json
from scipy.special import logsumexp
def combine(x,q,d,side):
 data=feature(d.grid,x)
 pred=side(t.from_numpy(data[:,None]).cuda()).cpu().numpy()
 return .78*pred+.54*q
def proposals(q,seq):
 codes=np.array([AA.index(a) for a in seq])
 bg=np.array([8.3,1.4,5.5,6.7,3.9,7.2,2.3,5.8,5.9,9.6,2.4,4.1,4.7,3.9,5.5,6.6,5.3,6.9,1.1,2.9])
 scores=(log_softmax(q,1)-np.log(bg/bg.sum()))[:,codes].clip(-4,4)
 # Local register support from both ends, permitting unsupported tips.
 def sweep(a):
  result=np.zeros_like(a)
  for i in range(1,len(a)):
   result[i,1:]=np.maximum(0,result[i-1,:-1]+a[i-1,:-1]-.18)
  return result
 support=scores+sweep(scores)+sweep(scores[::-1,::-1])[::-1,::-1]
 best=support.argmax(1)
 for i,j in enumerate(best):
  val=support[i,j]
  rivals=np.delete(support[i],j)
  gap=val-logsumexp(rivals)
  if val>=np.log(len(seq))+.5 and gap>1.8:yield i,j,gap
@t.no_grad()
def run(e,inp,out,side):
 d=Density(f'input/{e}/map.mtz')
 seq=Path(f'input/{e}/seq.fa').read_text().splitlines()[1]
 z=np.load(inp/e/'seq/frags.npz')
 chains=[relax(z[f'x{i}']) for i in range(len(z.files)//2)]
 q=combine(np.concatenate(chains),np.concatenate([z[f'q{i}'] for i in range(len(chains))]),d,side)
 qs=np.split(q,np.cumsum(list(map(len,chains)))[:-1])
 matches=[]
 for k,a in enumerate(qs):
  for i,j,gap in proposals(a,seq):matches.append((gap,k,i,j))
 calls={};used=set()
 for val,k,i,j in sorted(matches,reverse=True):
  if j in used:continue
  calls[k,i]=j;used.add(j)
 for k,a in enumerate(qs):
  for i in range(len(a)):
   if (k,i) not in calls:continue
   j=calls[k,i]
   if calls.get((k,i-1),-9)!=j-1 and calls.get((k,i+1),-9)!=j+1:del calls[k,i]
 out=out/e/'seq';out.mkdir(parents=True,exist_ok=True)
 write_backbone(out/'backbone.cif',chains,d)
 s=g.read_structure(str(out/'backbone.cif'))
 for k,c in enumerate(s[0]):
  for i,r in enumerate(c):
   if (k,i) in calls:
    j=calls[k,i];r.name=THREE[AA.index(seq[j])];r.seqid=g.SeqId(j+1,' ')
   else:r.seqid=g.SeqId(1001+i,' ')
 s.make_mmcif_document().write_file(str(out/'model.cif'))
 metrics=geometry_report(chains)
 (out/'geometry.json').write_text(json.dumps(metrics,indent=2))
 np.savez(out/'logits.npz',**{str(i):a for i,a in enumerate(qs)})
 print(e,sum(map(len,chains)),len(calls),len(metrics['severe_geometry_issues']),flush=True)
