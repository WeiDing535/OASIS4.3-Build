from pathlib import Path
import sys,os
import rescue,bridge2 as bridge,numpy as np
from polish import polish
from refine import finish
def full(d,e):
 cwd=Path.cwd();os.chdir(d)
 try:
  s=bridge.bridge(Path('.'),e)
  seq=Path('input',e,'seq.fa').read_text().splitlines()[1]
  return finish(polish(s,np.load('fit9000/'+e+'/seq/logits.npz'),seq),np.load('fit9000/'+e+'/seq/logits.npz'),seq)
 finally:os.chdir(cwd)
