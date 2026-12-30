from rescue import *
def bridge(root,e):
 s=g.read_structure(str(root/(e+'.cif')))
 seq=(root/'input'/e/'seq.fa').read_text().splitlines()[1]
 z=np.load(root/'fit9000'/e/'seq/logits.npz')
 bg=np.array([8.3,1.4,5.5,6.7,3.9,7.2,2.3,5.8,5.9,9.6,2.4,4.1,4.7,3.9,5.5,6.6,5.3,6.9,1.1,2.9])
 used={r.seqid.num-1:r for c in s[0] for r in c if r.name!='UNK'}
 for turn in range(4):
  candidates=[]
  for k,c in enumerate(s[0]):
   if not any(r.name=='UNK' for r in c):continue
   a=(log_softmax(z[str(k)],1)-np.log(bg/bg.sum()))[:,[AA.index(x) for x in seq]].clip(-3,4)
   for group in np.split(np.array([i for i,r in enumerate(c) if r.name=='UNK']),np.where(np.diff([i for i,r in enumerate(c) if r.name=='UNK'])>1)[0]+1):
    first,last=group[0],group[-1];n=len(group);opts=[]
    for j in range(len(seq)-n+1):
     if any(p in used for p in range(j,j+n)):continue
     score=a[group,j+np.arange(n)].sum();anch=0
     for p,i,d in [(j,first,-1),(j+n-1,last,1)]:
      if 0<=i+d<len(c):
       if c[i+d].seqid.num-1==p+d:score+=6;anch+=1
       else:score-=4
      for h in range(1,11):
       if p+d*h not in used:continue
       r=used[p+d*h]
       dist=s.cell.find_nearest_image(c[i]['CA'][0].pos,r['CA'][0].pos).dist()
       if dist>3.84*h+1.6:score-=25
       elif h==1:
        score+=4-min(15,((dist-3.8)/.65)**2)
        if dist<4.9:anch+=1
       elif h<=4:score+=1.5
       break
     opts.append((score,j,anch))
    if not opts:continue
    opts.sort(reverse=True);val,j,anch=opts[0];gap=val-logsumexp([0]+[v[0] for v in opts[1:]])
    if gap>1.5 and val>2.5 and (anch or n>=4):candidates.append((gap,k,first,j,n))
  if not candidates:break
  for gap,k,i,j,n in sorted(candidates,reverse=True):
   if any(p in used for p in range(j,j+n)):continue
   for l in range(n):
    r=s[0][k][i+l];r.seqid=g.SeqId(j+l+1,' ');r.name=g.expand_one_letter_sequence(seq[j+l],g.ResidueKind.AA)[0];used[j+l]=r
 return s
