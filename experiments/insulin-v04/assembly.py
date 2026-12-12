from pool_frag import *
from scipy.optimize import milp,LinearConstraint,Bounds
def anchors(chains):
 pool={}
 for name,x in chains.items():
  if len(x)<4:continue
  sd=sulfur_distances(x,d,lib['entries']['CYS'],sites)
  if sd.min()>1: continue
  sc=target.scores(d,x)
  quality=d.score(x)
  for k,(_,word) in enumerate(seq):
   for i,j in zip(*np.where(sd<1)):
    for b,letter in enumerate(word):
     if letter!='C':continue
     off=b-i
     for lo in range(max(0,-off),i+1):
      for hi in range(max(i+1,lo+4),min(len(x),len(word)-off)+1):
       w=word[lo+off:hi+off]
       ids=[r for r in range(lo,hi) if word[r+off]=='C']
       if any(sd[r].min()>1.1 for r in ids):continue
       ss=tuple(sd[r].argmin() for r in ids)
       if len(ss)!=len(set(ss)):continue
       value=sum(sc[l,ALPHABET.index(aa)]+.65*(quality[l]-2) for l,aa in enumerate(w,lo))-sum(sd[r].min()*2 for r in ids)-2+2*(lo+off==0)+2*(hi+off==len(word))
       key=(k,lo+off,hi+off,ss)
       if value>pool.get(key,(-100,))[0]:pool[key]=(value,name,lo)
 keys=list(pool)
 rows=[[int(s in ss) for _,_,_,ss in keys] for s in range(len(sites))]
 for t,(_,word) in enumerate(seq):
  rows.extend([[int(k==t and lo<=r<hi) for k,lo,hi,_ in keys] for r in range(len(word))])
 result=milp([-pool[key][0] for key in keys],integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(rows,[1]*len(sites)+[0]*(len(rows)-len(sites)),1))
 out=[]
 for idx in np.where(result.x>.5)[0]:
  k,b,end,ss=keys[idx];score,name,i=pool[keys[idx]]
  print(k,b+1,end,ss,name,i,round(score,2),flush=True)
  out.append((k,b,end,chains[name][i:i+end-b]))
 return sorted(out)
if __name__=='__main__':anchors(collect())
