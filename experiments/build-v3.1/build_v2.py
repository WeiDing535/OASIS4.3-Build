"""Run from Phase30-01. The input directory contains one subfolder per protein,
each with map.mtz (FWT PHWT) and seq.fa. Output folder must be new."""
from pathlib import Path
import sys,os,shutil
import torch as t,numpy as np,gemmi as g
import infer,loose,place_seq,rescue,bridge
from enhance import enhance
from feedback import correct
from polish import polish
def run(source,output):
 origin=Path.cwd()
 source=Path(source).resolve();output=Path(output).resolve();output.mkdir(parents=True)
 t.set_num_threads(1)
 side=place_seq.classifier();side.load_state_dict(t.load('side.pt',weights_only=True));side.eval()
 net=infer.model();net.eval();infer.net=net
 weights={n:t.load(f'net{n}.pt',weights_only=True) for n in (1800,9000)}
 try:
  for p in sorted(source.iterdir()):
   if not (p/'map.mtz').exists():continue
   e=p.name
   src=str(p/'map.mtz');res=g.read_mtz_file(src).resolution_high()
   seq=''.join((p/'seq.fa').read_text().splitlines()[1:]).strip().upper()
   assert seq and set(seq)<=set(rescue.AA)
   def setup(stage):
    d=output/stage;inp=d/'input'/e;inp.mkdir(parents=True)
    (inp/'seq.fa').write_text('>'+e+'\n'+seq+'\n')
    os.chdir(d)
    return d,str(inp/'map.mtz')
   net.load_state_dict(weights[1800])
   for stage in ['first','feedback']:
    d,f=setup(stage)
    if stage=='first':shutil.copyfile(src,f);enhance(f)
    else:correct(g.read_mtz_file(src),output/'first'/(e+'.cif')).write_to_file(f)
    a=infer.infer(e,6).astype('f');np.save(e+'.npy',a)
    loose.build(e,d,d/'cnn',6)
    place_seq.run(e,d/'cnn',d/'fit9000',side)
    rescue.rescue(d,e).make_mmcif_document().write_file(e+'.cif')
    Path(e+'.npy').unlink()
   s=bridge.bridge(d,e)
   z=np.load(d/'fit9000'/e/'seq/logits.npz')
   extra=None
   if res<2:
    d,f=setup('aux');shutil.copyfile(src,f)
    net.load_state_dict(weights[9000])
    b=infer.infer(e,6).astype('f');b[:,12]-=1.15
    np.save(e+'.npy',np.vstack([a,b]))
    shutil.copyfile(output/'feedback'/'input'/e/'map.mtz',f)
    loose.build(e,d,d/'cnn',6)
    from geom import relax
    fragments=np.load(d/'cnn'/e/'seq/frags.npz')
    from phasebuild.trace import write_backbone
    write_backbone(d/(e+'.cif'),[relax(fragments[f'x{i}']) for i in range(len(fragments.files)//2)],loose.Density(f))
    extra=g.read_structure(e+'.cif')
    Path(e+'.npy').unlink()
   from refine import finish
   finish(polish(s,z,seq,extra),z,seq,extra).make_mmcif_document().write_file(str(output/(e+".cif")))
 finally:os.chdir(origin)
