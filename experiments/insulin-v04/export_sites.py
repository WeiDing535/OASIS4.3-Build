from search import *
best=max(map(json.loads,open('sol')))
x=np.array(best[1])*m.cell.a/N
print(best[0],np.linalg.norm(x[:3]-x[3:],axis=1))
for tag,sign in [('plus',1),('minus',-1)]:
 with open(tag+'.pdb','w') as f:
  c=m.cell
  print(f'CRYST1{c.a:9.3f}{c.b:9.3f}{c.c:9.3f}{c.alpha:7.2f}{c.beta:7.2f}{c.gamma:7.2f} {m.spacegroup.hm:<11}',file=f)
  for i,(u,v,w) in enumerate(sign*x,1):
   print(f'ATOM  {i:5}  SG  CYS X{i:4}    {u:8.3f}{v:8.3f}{w:8.3f}  1.00 25.00           S',file=f)
