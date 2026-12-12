from beam import *
from quality import assess
from phasebuild.atom_validation import atom_geometry_report
import json,shutil
def measure(name):
 path=Path(name)/'finish'
 report=json.loads((path/'refinement_report.json').read_text())
 if not report['free_flags_preserved']:raise ValueError(name)
 st=gemmi.read_structure(str(path/'model.cif'))
 if len(st[0])!=len(seq):raise ValueError(name)
 for c,(_,expected) in zip(st[0],seq):
  if ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in c)!=expected:
   raise ValueError('Chain sequence changed')
 geo=atom_geometry_report(st,lib)
 weak=sum(len(r['weak_atoms']) for r in assess(st,w,d))
 return dict(name=name,weak=weak,clashes=len(geo['severe_nonbonded_contacts_below_1p8A']),r_work=report['statistics']['final']['r_work'])
if __name__=='__main__':
 rows=[measure(n) for n in sys.argv[1:]]
 print(rows,flush=True)
 eligible=[r for r in rows if r['clashes']==0 and r['weak']<=6]
 best=min(eligible,key=lambda a:a['r_work'])
 path=Path(best['name'])/'finish'
 for src,dst in [('model.cif','primary_model.cif'),('refined.mtz','primary_refined.mtz')]:shutil.copyfile(path/src,dst)
 summary=dict(selected=best['name'],candidates=rows,metrics=json.loads((path/'refinement_report.json').read_text())['statistics']['final'])
 Path('summary.json').write_text(json.dumps(summary,indent=2)+'\n')
