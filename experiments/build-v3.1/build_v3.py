"""Run in Phase30-V3: python build_v3.py map.mtz seq.fa NEW_DIRECTORY"""
from pathlib import Path
import os,sys,shutil
import build_v2,candidate
from iteratefast import t,g,np
import infer,loose,bounded,rescue,bridge
from polish import polish
from refine import finish
from feedback import correct
from choose import raw
from union import combine
from extend import grow
from tip import add
def mix(m,e,model,src):
 # blend independent map estimate with model-guided update
 q=correct(g.read_mtz_file(str(src(e)/'map.mtz')),model)
 a=m.array;h=a[:,:3].astype('i')
 mask=~m.spacegroup.operations().centric_flag_array(h).astype(bool)
 f=g.read_mtz_file(str(src(e)/'map.mtz'))
 z=np.exp(1j*np.deg2rad(a[:,4]))+.68*np.exp(1j*np.deg2rad(q.array[:,4]))
 a[mask,4]=np.angle(z[mask],deg=True)
 a[:,3]=f.array[:,3]*np.exp(.65*m.make_1_d2_array()*m.resolution_high()**2)
 return m
def feedback_pass(root,work,items,initial):
 t.set_num_threads(1)
 side=bounded.classifier();side.load_state_dict(t.load('side.pt',weights_only=True));side.eval()
 net=infer.model();net.load_state_dict(t.load('net1800.pt',weights_only=True));net.eval();infer.net=net
 work.mkdir(exist_ok=True)
 wd=Path.cwd()
 for e in items:
  source=root(e)
  st=g.read_structure(str(initial/(e+".cif")))
  if sum(r.name!="UNK" for c in st[0] for r in c)>=.96*len((source/"seq.fa").read_text().splitlines()[1]):print("skip",e,flush=True);continue
  os.chdir(work)
  try:
   p=Path('input')/e;p.mkdir(parents=True,exist_ok=True)
   m=g.read_mtz_file(str(initial/"input"/e/'map.mtz'))
   mix(m,e,initial/(e+".cif"),root)
   m.write_to_file(str(p/'map.mtz'));shutil.copyfile(source/'seq.fa',p/'seq.fa')
   net.load_state_dict(t.load(wd/"net1800.pt",weights_only=True));v=infer.infer(e,6).astype("f")
   alt=1600 if m.resolution_high()>2.5 else 9000
   net.load_state_dict(t.load(wd/f"net{alt}.pt",weights_only=True));u=infer.infer(e,4).astype("f");u[:,12]-=.45;v=np.vstack([v,u]);np.save(e+'.npy',v)
   loose.build(e,Path('.'),Path('cnn'),8)
   bounded.run(e,Path('cnn'),Path('fit9000'),side)
   rescue.rescue(Path('.'),e).make_mmcif_document().write_file(e+'.cif')
   s=bridge.bridge(Path('.'),e);z=np.load('fit9000/'+e+'/seq/logits.npz')
   seq=(p/'seq.fa').read_text().splitlines()[1]
   s=finish(polish(s,z,seq),z,seq)
   for k in reversed(range(len(s[0]))):
    c=s[0][k]
    if all(r.name=="UNK" for r in c) and (m.resolution_high()<2.5 or len(c)<=4):del s[0][k]
   s.make_mmcif_document().write_file(e+'.cif')
  finally:os.chdir(wd)
def choose(e,b,c,out,legacy,src):
 name=e+'.cif'
 paths=[b/name,legacy/name]
 res=g.read_mtz_file(str(src(e)/'map.mtz')).resolution_high()
 if c is not None:
  paths.insert(0,raw(c,e) if res>=1.6 else c/name)
 def quality(p):
  s=g.read_structure(str(p));chains=list(s[0])
  return sum(1 if r.name!='UNK' else .08 for h in chains for r in h)-.45*len(chains)
 if c is not None:
  if quality(paths[0])+.045*quality(paths[1])<quality(paths[1]):paths[:2]=paths[1::-1]
 elif quality(paths[1])>quality(paths[0])*1.015:paths=paths[::-1]
 s=combine(paths,1)
 if res<1.6:
  for k in reversed(range(len(s[0]))):
   if all(r.name=='UNK' for r in s[0][k]):del s[0][k]
 s.make_mmcif_document().write_file(str(out/name))
def run(mtz,fasta,out):
 out=Path(out).resolve();out.mkdir(parents=True)
 e='target';root=out/'source';p=root/e;p.mkdir(parents=True)
 src=lambda name:root/name
 lines=Path(fasta).read_text().splitlines()
 assert lines[0].startswith('>') and sum(line.startswith('>') for line in lines)==1
 seq=''.join(lines[1:]).upper().strip()
 (p/'seq.fa').write_text('>target\n'+seq+'\n')
 shutil.copyfile(mtz,p/'map.mtz')
 legacy=out/'legacy';b=out/'initial';c=out/'feedback'
 build_v2.run(root,legacy)
 candidate.build(src,b,[e],'clean4200.pt',6)
 feedback_pass(src,c,[e],b)
 name=e+'.cif'
 choose(e,b,c if (c/name).exists() else None,out,legacy,src)
 s=grow(g.read_structure(str(out/name)),g.read_structure(str(legacy/'first'/name)))
 grid=g.read_mtz_file(str(b/'input'/e/'map.mtz')).transform_f_phi_to_map('FWT','PHWT',sample_rate=3);grid.normalize()
 add(s,grid,seq).make_mmcif_document().write_file(str(out/'model.cif'))
