import gemmi as g,numpy as np
from pathlib import Path
from scipy.special import log_softmax
AA='ACDEFGHIKLMNPQRSTVWY'
def assign(r,seq,j):
 r.seqid=g.SeqId(int(j+1),' ');r.name=g.expand_one_letter_sequence(seq[j],g.ResidueKind.AA)[0]
def polish(s,z,seq,extra=None):
 # Local fallback where one shift has propagated through a long chain.
 bg=np.array([8.3,1.4,5.5,6.7,3.9,7.2,2.3,5.8,5.9,9.6,2.4,4.1,4.7,3.9,5.5,6.6,5.3,6.9,1.1,2.9])
 def scores(k):return (log_softmax(z[str(k)],1)-np.log(bg/bg.sum()))[:,[AA.index(x) for x in seq]].clip(-3,4)
 def index():return {r.seqid.num-1:(k,i) for k,c in enumerate(s[0]) for i,r in enumerate(c) if r.name!='UNK'}
 for k,c in enumerate(s[0]):
  if len(c)<80:continue
  a=scores(k);n=len(c);choices=[]
  for i in range(n):
   lo=max(0,i-12);hi=min(n,i+13)
   v=sum(a[t,t-lo:t-lo+len(seq)-(hi-lo)+1] for t in range(lo,hi))
   j=int(v.argmax());gap=v[j]-np.partition(v,-2)[-2]
   choices.append((j+i-lo,gap))
  for i,(j,gap) in enumerate(choices):
   if gap<5 or abs(j+1-c[i].seqid.num)!=1:continue
   if sum(t-h==j-i for h,(t,_) in enumerate(choices) if abs(h-i)<=4)>=5:
    c[i].name='UNK';c[i].seqid=g.SeqId(1001+i,' ')
  used=index()
  for i,(j,gap) in enumerate(choices):
   if c[i].name=='UNK' and gap>3 and j not in used:assign(c[i],seq,j);used[j]=(k,i)
 for k,c in enumerate(s[0]):
  if len(c)<8 or any(r.name!='UNK' for r in c):continue
  a=scores(k);n=len(c)
  v=np.array([a.diagonal(j).sum() for j in range(len(seq)-n+1)])
  j=int(v.argmax())
  if len(v)<2 or v[j]<2 or v[j]-np.partition(v,-2)[-2]<5:continue
  used=index();conf=[used[h] for h in range(j,j+n) if h in used]
  if len(conf)>n//4 or any(sum(r.name!='UNK' for r in s[0][l])>=n*.6 for l,i in conf):continue
  for l,i in conf:
   r=s[0][l][i];r.name='UNK';r.seqid=g.SeqId(1001+i,' ')
  for i,r in enumerate(c):assign(r,seq,j+i)
 # Retry unused long fragments after resolving overlapping registers.
 for k,c in enumerate(s[0]):
  if len(c)<7 or any(r.name!="UNK" for r in c):continue
  a=scores(k);n=len(c);used=index();opts=[]
  for j in range(len(seq)-n+1):
   if any(h in used for h in range(j,j+n)):continue
   val=a.diagonal(j).sum();links=0;conflicts=set()
   for i,d in [(0,-1),(n-1,1)]:
    for h in range(1,8):
     if j+i+d*h not in used:continue
     l,u=used[j+i+d*h];r=s[0][l][u]
     dist=s.cell.find_nearest_image(c[i]["CA"][0].pos,r["CA"][0].pos).dist()
     if dist>3.85*h+1.2:
      if sum(t.name!="UNK" for t in s[0][l])<=3:conflicts.add(l);continue
      val-=30
     else:links+=1
     break
   if links==2:opts.append((val,j,conflicts))
  opts.sort(reverse=True,key=lambda x:x[0])
  if not opts or opts[0][0]<3 or (len(opts)>1 and opts[0][0]-opts[1][0]<2):continue
  _,j,conflicts=opts[0]
  for l in conflicts:
   for t,r in enumerate(s[0][l]):r.name="UNK";r.seqid=g.SeqId(1001+t," ")
  for i,r in enumerate(c):assign(r,seq,j+i)
 if extra is None:return s
 for k in reversed(range(len(s[0]))):
  if len(s[0][k])<=4 and all(r.name=='UNK' for r in s[0][k]):del s[0][k]
 used=index()
 def dist(r,q):return s.cell.find_nearest_image(r['CA'][0].pos,q['CA'][0].pos).dist()
 def get(a):return s[0][used[a][0]][used[a][1]]
 for a,b in zip(sorted(used),sorted(used)[1:]):
  if not 4<=b-a<=9:continue
  options=[]
  for c in extra[0]:
   if len(c)<3 or len(c)>12:continue
   for i in range(len(c)-2):
    if not 3.1<dist(c[i],get(a))<4.55:continue
    n=min(len(c)-i,b-a-1)
    if dist(c[i+n-1],get(b))>3.9*(b-a-n)+.6:continue
    if any(dist(c[i+l],r)<2.95 for l in range(n) for chain in s[0] for r in chain):continue
    options.append((n,i,c))
  if len(options)==1:
   n,i,c=options[0];q=g.Chain('X'+str(a))
   for l in range(n):
    r=c[i+l].clone();assign(r,seq,a+l+1);q.add_residue(r)
   s[0].add_chain(q)
 return s
