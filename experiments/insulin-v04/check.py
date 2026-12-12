import json,sys,gemmi
from pathlib import Path
from phasebuild.data import Density
from phasebuild.sidechain_evaluate import evaluate_sidechains
from quality import assess
from phasebuild.atom_validation import atom_geometry_report
from phasebuild.rotamers import load_library
root=(Path(__file__).resolve().parents[1]/'github-insulin-v02')
g=Path.cwd().parent/'inputs'
if not g.is_dir(): g=Path.cwd()/'inputs'
repo=root
lib=load_library(repo/'models/rotamers_1tqw_v08.json')
d=Density('assigned-work.mtz')
s=Density(g/'map_phases.mtz')
for name in sys.argv[1:]:
 folder=Path(name)
 run=folder/'finish'
 model=run/'model.cif'
 stats=json.loads((run/'refinement_report.json').read_text())['statistics']['final']
 structure=gemmi.read_structure(str(model))
 weak=assess(structure,d,s)
 geo=atom_geometry_report(structure,lib)
 evaluation=evaluate_sidechains(model,repo/'validation_ten_cases/inputs/ins/ipcas_test_915.1_refmac1.pdb')
 b=evaluation['backbone_summary']
 report=dict(stats=stats,weak=weak,geometry=geo,evaluation=evaluation)
 Path(name+'-audit.json').write_text(json.dumps(report,indent=2))
 print(name,stats['r_work'],stats['r_free'],b['matched_residues'],b['n_ca_c_correct_residues'],b['sequence_evaluation']['assigned_residues'],b['sequence_evaluation']['correct_type_with_ca_match'],evaluation['sidechain_atoms_within_cutoff'],len(geo['severe_nonbonded_contacts_below_1p8A']),sum(len(a['weak_atoms']) for a in weak))
