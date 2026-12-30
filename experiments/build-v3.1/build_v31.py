from pathlib import Path
from scipy.ndimage import gaussian_filter
import os,sys,shutil
from iteratefast import t,g,np
import infer,loose,bounded,rescue,bridge
from polish import polish
from refine import finish
def adjust(m,b,scale):
 a=m.array;a[:,3]*=np.exp(b*m.make_1_d2_array()*m.resolution_high()**2)
 if not scale:return m
 grid=m.transform_f_phi_to_map('FWT','PHWT',sample_rate=3);grid.normalize()
 x=grid.array;sig=4.0/np.array([grid.spacing[0],grid.spacing[1],grid.spacing[2]])
 var=gaussian_filter(x*x,sig,mode='wrap')
 x[:]*=((.25+var)/1.25)**(-scale/2)
 z=g.transform_map_to_f_phi(grid).get_value_by_hkl(a[:,:3].astype('i'))
 a[:,3]=abs(z);a[:,4]=np.angle(z,deg=True)
 return m
def variants(e,out,src):
 wd=Path.cwd()
 t.set_num_threads(1)
 side=bounded.classifier();side.load_state_dict(t.load('side.pt',weights_only=True));side.eval()
 net=infer.model();infer.net=net;net.eval()
 for tag,folder in [("den",out/"initial"/"input"/e)]:
  for b,scale in [(0,1),(.7,1),(-.7,1),(0,0)]:
   sub=out/f'local-{tag}-{b}-{scale}';p=sub/'input'/e;p.mkdir(parents=True,exist_ok=True)
   m=adjust(g.read_mtz_file(str(folder/'map.mtz')),b,scale)
   m.write_to_file(str(p/'map.mtz'));shutil.copyfile(src(e)/'seq.fa',p/'seq.fa')
   os.chdir(sub)
   for w in [1600,1800,9000]:
    net.load_state_dict(t.load(wd/f'net{w}.pt',weights_only=True))
    v=infer.infer(e,5).astype('f');np.save(e+'.npy',v)
    loose.build(e,Path('.'),Path('cnn'),5)
    bounded.run(e,Path('cnn'),Path('fit9000'),side)
    rescue.rescue(Path('.'),e).make_mmcif_document().write_file(e+'.cif')
    s=bridge.bridge(Path('.'),e);z=np.load('fit9000/'+e+'/seq/logits.npz')
    seq=(p/'seq.fa').read_text().splitlines()[1]
    s=finish(polish(s,z,seq),z,seq)
    s.make_mmcif_document().write_file(str(w)+'.cif')
   os.chdir(wd)
from consensus import consensus
import build_v3
def run(mtz,fasta,folder):
 out=Path(folder).resolve()
 build_v3.run(mtz,fasta,out)
 e='target';p=out/'source'/e
 seq=(p/'seq.fa').read_text().splitlines()[1]
 model=out/'model.cif'
 s=g.read_structure(str(model))
 if sum(r.name!='UNK' for chain in s[0] for r in chain)>=.70*len(seq):return
 variants(e,out,lambda key:p)
 files=sorted(out.glob('local-den-*/*00.cif'))
 assert len(files)==12
 files+=[out/'legacy/target.cif',out/'legacy/first/target.cif',out/'initial/target.cif']
 if (out/'feedback/target.cif').exists():files.append(out/'feedback/target.cif')
 consensus(files,seq,p/'map.mtz',out/'consensus.cif',1)
 shutil.copyfile(model,out/'before.cif')
 shutil.copyfile(out/'consensus.cif',model)
if __name__=='__main__':run(*sys.argv[1:])
