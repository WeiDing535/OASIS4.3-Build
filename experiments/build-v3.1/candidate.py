from pathlib import Path
import os,sys,shutil
from iteratefast import restore,load,t,g,np
import infer,loose,bounded,rescue,bridge
from polish import polish
from refine import finish
def build(root,work,items,weights,it):
 t.set_num_threads(1)
 den=load(weights);side=bounded.classifier();side.load_state_dict(t.load('side.pt',weights_only=True));side.eval()
 net=infer.model();net.load_state_dict(t.load('net1800.pt',weights_only=True));net.eval();infer.net=net
 work.mkdir(exist_ok=True)
 wd=Path.cwd()
 for e in items:
  source=root(e)
  os.chdir(work)
  try:
   p=Path('input')/e;p.mkdir(parents=True,exist_ok=True)
   m=g.read_mtz_file(str(source/'map.mtz'))
   restore(m,den,it,.16)
   m.array[:,3]*=np.exp(.18*m.make_1_d2_array()*m.resolution_high()**2)
   m.write_to_file(str(p/'map.mtz'));shutil.copyfile(source/'seq.fa',p/'seq.fa')
   v=infer.infer(e,6).astype('f');np.save(e+'.npy',v)
   loose.build(e,Path('.'),Path('cnn'),6)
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
