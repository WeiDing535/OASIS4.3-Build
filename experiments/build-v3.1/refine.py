from polish import *
from geom import relax
def align(s,z,seq):
 for k,c in enumerate(s[0]):
  n,m=len(c),len(seq)
  if n<80:continue
  bg=np.array([8.3,1.4,5.5,6.7,3.9,7.2,2.3,5.8,5.9,9.6,2.4,4.1,4.7,3.9,5.5,6.6,5.3,6.9,1.1,2.9])
  a=(log_softmax(z[str(k)],1)-np.log(bg/bg.sum()))[:,[AA.index(x) for x in seq]].clip(-3,4)
  for h in s[0]:
   if h.name!=c.name:
    for r in h:
     if r.name!='UNK':a[:,r.seqid.num-1]=-1000
  v=np.zeros((n+1,m+1));v[:,0]=-5*np.arange(n+1)
  for i in range(n):
   row=np.maximum(v[i,:-1]+a[i],v[i,1:]-5)
   p=5*np.arange(m)
   v[i+1,1:]=np.maximum.accumulate(row+p)-p
  i=n;j=int(v[n].argmax());calls={}
  while i and j:
   if abs(v[i,j]-v[i-1,j-1]-a[i-1,j-1])<1e-5:
    calls[i-1]=j-1;i-=1;j-=1
   elif abs(v[i,j]-v[i-1,j]+5)<1e-5:i-=1
   else:j-=1
  orig=sum(a[i,r.seqid.num-1] if r.name!='UNK' else -5 for i,r in enumerate(c))
  if v[n].max()<orig+6:continue
  for i,r in enumerate(c):
   if i in calls:assign(r,seq,calls[i])
   else:r.seqid=g.SeqId(1001+i,' ');r.name='UNK'
def points(c):return np.array([[list(r[k][0].pos) for k in ['N','CA','C','O']] for r in c])
def trim(s):
 for i,c in enumerate(s[0]):
  for k in [0,-1]:
   if len(c)<2:continue
   a=c[k]['CA'][0].pos
   if any(s.cell.find_nearest_image(r['CA'][0].pos,a).dist()<2.8 for j,h in enumerate(s[0]) if i!=j and len(h)>=len(c) for r in h):del c[k]
def finish(s,z,seq,extra=None):
 from close import closure
 align(s,z,seq);trim(s);return closure(s)
