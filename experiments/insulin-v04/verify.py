"""Compare completed independent runs and check reflection masks."""
import hashlib,json,sys
from pathlib import Path
import gemmi
import numpy as np

def read(p):
 return json.loads(p.read_text())

def digest(path):
 return hashlib.sha256(path.read_bytes()).hexdigest()

def audit(root):
 sad=gemmi.read_mtz_file(str(root/'sad.mtz'))
 work={tuple(row[:3]) for row in sad.array if row[3]!=0}
 files=['inputs/map_phases.mtz','anchor-work.mtz','joined/complete-work.mtz','joined/repacked-work.mtz']
 counts={}
 for path in files:
  mtz=gemmi.read_mtz_file(str(root/path))
  if any(tuple(row[:3]) not in work for row in mtz.array):
   raise ValueError('Unknown or free HKL in '+path)
  counts[path]=mtz.nreflections
 for step in ['anchor','joined/complete','joined/repacked','joined/polish']:
  report=read(root/step/'finish/refinement_report.json')
  if not report['free_flags_preserved']:raise ValueError(step)
 summary=read(root/'joined/summary.json')
 files+=['sad.mtz','insulin-chains.fasta','first/sites.pdb','inputs/native.mtz','anchor/built.cif',
         'joined/primary_model.cif','joined/primary_refined.mtz','joined/summary.json']
 return dict(hashes={p:digest(root/p) for p in files},feedback_counts=counts,
             free_flags=int(np.count_nonzero(sad.array[:,3]==0)),summary=summary)

if __name__=='__main__':
 a,b=map(Path,sys.argv[1:])
 left,right=audit(a),audit(b)
 if left!=right:
  raise ValueError([p for p,h in left['hashes'].items() if right['hashes'][p]!=h])
 print(json.dumps(dict(reproduced=True,**left),indent=2))
