from refine import points,g,np,relax
def unit(x):return x/max(1e-8,np.linalg.norm(x))
def closure(s):
 ends={c[-1].seqid.num:c for c in s[0] if len(c)>=6 and c[-1].name!='UNK'}
 O=np.array(s.cell.orth.mat);F=np.array(s.cell.frac.mat)
 for c in s[0]:
  if len(c)<6 or c[0].seqid.num+1!=c[1].seqid.num:continue
  p=ends.get(c[0].seqid.num-1)
  if p is None or p.name==c.name:continue
  a=points(p);b=points(c)
  if s.cell.find_nearest_image(p[-1]['C'][0].pos,c[0]['N'][0].pos).dist()<4:continue
  if s.cell.find_nearest_image(p[-1]['CA'][0].pos,c[0]['CA'][0].pos).dist()<4.6:continue
  _,A,C,D=a[-1];v=-unit(unit(A-C)+unit(D-C));w=unit((C-A)-v@(C-A)*v)
  N=C+1.33*v;B=N+1.46*(.52*v+.854*w)
  ops=[]
  for op in s.find_spacegroup().operations():
   mat=np.array(op.float_seitz());R=O@mat[:3,:3]@F;t=O@mat[:3,3]
   t+=O@np.rint(F@(B-R@b[1,1]-t))
   ops.append((np.linalg.norm(B-R@b[1,1]-t),R,t))
  gap,R,t=min(ops,key=lambda z:z[0])
  if not 2.6<gap<5.4:continue
  y=b@R.T+t
  if not 4.6<np.linalg.norm(A-y[1,1])<7.9:continue
  E,H=y[1,:2];T=unit(H-B);U=unit((H-E)-T@ (H-E)*T)
  P=B+1.4*T+.63*U
  y[0]=[N,B,P,P+1.23*unit(unit(P-B)+unit(P-E))]
  fit=relax(np.concatenate([a,y]))
  if np.max(np.linalg.norm(fit[:,1]-np.vstack([a,y])[:,1],axis=1))>1.5:continue
  for chain,xyz in [(p,fit[:len(p)]),(c,(fit[len(p):]-t)@R)]:
   for r,aa in zip(chain,xyz):
    for k,pt in zip(['N','CA','C','O'],aa):r[k][0].pos=g.Position(*pt)
  print('rebuilt junction',c[0].seqid.num,gap)
 return s
