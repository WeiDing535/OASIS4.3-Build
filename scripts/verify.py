from pathlib import Path
import json,hashlib,sys
import gemmi

def inspect(root):
    native=gemmi.read_mtz_file(str(root/'inputs/native.mtz'))
    flags={tuple(x[:3]):x[5] for x in native.array}
    counts={}
    for name in ('initial','work','refined-work'):
        rows=gemmi.read_mtz_file(str(root/(name+'.mtz'))).array
        if any(flags[tuple(r[:3])]==0 for r in rows):
            raise ValueError('Free reflection in '+name)
        counts[name]=len(rows)
    for name in ['omit']+[f'beam{i}/finish' for i in range(4)]+['repack/finish']:
        r=json.loads((root/name/'refinement_report.json').read_text())
        if not r['free_flags_preserved']:raise ValueError(name)
    output=gemmi.read_mtz_file(str(root/'primary_refined.mtz'))
    if flags!={tuple(x[:3]):x[5] for x in output.array}:raise ValueError('Output flags mismatch')
    paths=['initial.mtz','omit/model.cif','work.mtz','refined-work.mtz','primary_model.cif','primary_refined.mtz','summary.json']
    return dict(work_rows=counts,free_count=sum(int(v==0) for v in flags.values()),refinements=6,
                sha256={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in paths})
roots=[Path(p).resolve() for p in sys.argv[1:]]
if len(set(roots))!=2:raise ValueError('Two independent run directories required')
a,b=map(inspect,roots)
if a!=b:raise ValueError('Different outputs')
print(json.dumps(dict(reproduced=True,**a),indent=2))
