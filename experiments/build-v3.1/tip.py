from pathlib import Path
from close import unit
from refine import g,np,points,relax
def cone(x,y,z,angle):
 axis=unit(z-y);u=unit(np.cross(y-x,axis));v=np.cross(axis,u)
 for deg in range(0,360,15):
  d=np.deg2rad(deg);a=np.deg2rad(angle)
  yield -np.cos(a)*axis+np.sin(a)*(u*np.cos(d)+v*np.sin(d))
def add(s,grid,seq):
 used={r.seqid.num:r for c in s[0] if len(c)>1 for r in c if r.name!='UNK'}
 def density(x):return grid.interpolate_value(g.Position(*x))
 def dist(x,r):return s.cell.find_nearest_image(g.Position(*x),r['CA'][0].pos).dist()
 for c in s[0]:
  if len(c)<8 or c[-1].name=='UNK':continue
  i=c[-1].seqid.num+1
  if i in used or i>len(seq) or any(r.name!='UNK' and r.seqid.num==i for ch in s[0] for r in ch):continue
  x=points(c)
  _,A,C,D=x[-1];v=-unit(unit(A-C)+unit(D-C));w=unit((C-A)-v@(C-A)*v)
  N=C+1.33*v;B=N+1.46*(.52*v+.854*w)
  if density(B)<1 or density(N)<.5:continue
  if any(dist(B,r)<3.15 for h in s[0] for r in h):continue
  nextpos=next((j for j in range(i+1,i+7) if j in used),None)
  if nextpos and dist(B,used[nextpos])>4*(nextpos-i)+1.3:continue
  opts=[]
  for d in cone(C,N,B,111):
   P=B+1.525*d
   if density(P)<.25 or np.linalg.norm(P-C)<2.8:continue
   for o in cone(N,B,P,121):
    Q=P+1.231*o
    if density(Q)<.4 or np.linalg.norm(Q-C)<2.9:continue
    opts.append((density(P)+density(Q),P,Q))
  if not opts:continue
  val,P,Q=max(opts,key=lambda a:a[0])
  if val<1.6:continue
  fit=relax(np.vstack([x[-4:],np.array([[N,B,P,Q]])]))[-1]
  r=c[-1].clone();r.name=g.expand_one_letter_sequence(seq[i-1],g.ResidueKind.AA)[0];r.seqid=g.SeqId(i,' ')
  for k,t in zip(['N','CA','C','O'],fit):r[k][0].pos=g.Position(*t)
  if any(s.cell.find_nearest_image(atom.pos,b.pos).dist()<2.2 for atom in [r['C'][0],r['O'][0]] for h in s[0] for q in h for b in q):continue
  from phasebuild.validation import peptide_valid,peptide_metrics
  if not peptide_valid(peptide_metrics(x[-1],fit)):continue
  print('add',c.name,i)
  c.add_residue(r);used[i]=c[-1]
 return s
