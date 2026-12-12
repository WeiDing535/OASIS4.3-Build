"""Select a complete insulin model using working reflections and geometry only."""
import json
from pathlib import Path
from shutil import copyfile

import gemmi
from choose_round import choose_round
from phasebuild.atom_validation import atom_geometry_report
from phasebuild.rotamers import load_library

models = (Path(__file__).resolve().parents[1]/'github-insulin-v02') / 'models'
library = load_library(models / 'rotamers_1tqw_v08.json')
records = []
for name in ('complete', 'repacked', 'polish'):
    folder = Path(name) / 'finish'
    report = json.loads((folder / 'refinement_report.json').read_text())
    if not report['free_flags_preserved']:
        raise ValueError('Refinement changed the original reflection partition')
    structure = gemmi.read_structure(str(folder / 'model.cif'))
    geometry = atom_geometry_report(structure, library)
    assigned = sum(res.name != 'UNK' for chain in structure[0] for res in chain)
    clashes = len(geometry['severe_nonbonded_contacts_below_1p8A'])
    records.append(dict(name=name, assigned=assigned, severe_clashes=clashes,
                        r_work=report['statistics']['final']['r_work']))
index = choose_round(records)
if index is None:
    raise ValueError('No acceptable refinement round')
folder = Path(records[index]['name']) / 'finish'
copyfile(folder / 'model.cif', 'primary_model.cif')
copyfile(folder / 'refined.mtz', 'primary_refined.mtz')
metrics = json.loads((folder / 'refinement_report.json').read_text())['statistics']['final']
summary = dict(selected=records[index]['name'], rounds=records, metrics=metrics,
               rule='Minimum R-work without losing assignments or increasing severe contacts')
Path('summary.json').write_text(json.dumps(summary, indent=2)+'\n')
print(summary)
