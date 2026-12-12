from pathlib import Path
import gemmi
import numpy as np
from .data import fingerprint
def reflection_partition(path,fp='F',sigfp='SIGF',free='FreeR_flag',free_value=0):
    mtz=gemmi.read_mtz_file(str(path))
    expected={fp:'F',sigfp:'Q',free:'I'}
    for label,kind in expected.items():
        if mtz.column_labels().count(label)>1:
            raise ValueError('Ambiguous duplicate MTZ column: '+label)
        column=mtz.column_with_label(label)
        if column is None or column.type!=kind:
            raise ValueError('Required MTZ column/type missing: '+label+' / '+kind)
    f=np.asarray(mtz.column_with_label(fp));sigma=np.asarray(mtz.column_with_label(sigfp))
    flags=np.asarray(mtz.column_with_label(free))
    observed=np.isfinite(f)&np.isfinite(sigma)&(f>=0)&(sigma>0)
    if np.any(~np.isfinite(flags[observed])) or np.any(flags[observed]!=np.rint(flags[observed])):
        raise ValueError('Every usable observation must have an integer free-set flag')
    test=observed&(flags==free_value);work=observed&(flags!=free_value)
    if not test.any() or not work.any():
        raise ValueError('Existing free and work sets must both contain usable observations')
    values,counts=np.unique(flags[np.isfinite(flags)],return_counts=True)
    distances=mtz.make_d_array()[observed]
    return mtz,{'input':fingerprint(path),'fp':fp,'sigfp':sigfp,'free_column':free,
                'free_value':int(free_value),'flag_counts':{str(int(v)):int(n) for v,n in zip(values,counts)},
                'mtz_rows':mtz.nreflections,'usable_observations':int(observed.sum()),
                'usable_work':int(work.sum()),'usable_free':int(test.sum()),
                'resolution_high':mtz.resolution_high(),
                'observed_resolution_high':float(distances.min()),
                'observed_resolution_low':float(distances.max()),'flags_regenerated':False}


def verify_free_flags(before_mtz,after_mtz,free,fp,sigfp):
    def rows(mtz):
        labels=mtz.column_labels()
        result={tuple(r[:3].astype(int)):r for r in np.array(mtz,copy=False)}
        if len(result)!=mtz.nreflections:
            raise ValueError('Duplicate HKLs are not supported by this audit')
        return labels,result
    labels,before=rows(before_mtz);after_labels,after=rows(after_mtz)
    if after.keys()-before.keys():
        raise RuntimeError('Refinement added unexpected HKLs')
    missing=before.keys()-after.keys()
    for key in missing:
        row=before[key];f=row[labels.index(fp)];sigma=row[labels.index(sigfp)]
        if np.isfinite(f) and np.isfinite(sigma) and f>=0 and sigma>0:
            raise RuntimeError('Refinement removed an observed reflection')
    for key in after:
        a=before[key][labels.index(free)];b=after[key][after_labels.index(free)]
        if not (a==b or np.isnan(a) and np.isnan(b)):
            raise RuntimeError('Refinement changed an original free-set flag')
    return {'all_retained_flags_unchanged':True,'removed_unobserved_hkls':[[int(v) for v in k] for k in sorted(missing)],
            'scope':'Unobserved rows may be omitted; observed reflections may not be omitted by this adapter.'}
