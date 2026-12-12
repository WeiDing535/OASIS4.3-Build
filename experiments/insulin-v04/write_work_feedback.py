"""Write a feedback MTZ containing only reflections in the original working set."""
import argparse
import json
from pathlib import Path

import gemmi
import numpy as np


def indices(rows):
    return [tuple(int(value) for value in row[:3]) for row in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('refined', type=Path)
    parser.add_argument('native', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--free-value', type=int, default=0)
    args = parser.parse_args()
    source = gemmi.read_mtz_file(str(args.refined))
    native = gemmi.read_mtz_file(str(args.native))
    if (source.spacegroup.number != native.spacegroup.number or
            not np.allclose(source.cell.parameters, native.cell.parameters, atol=.01, rtol=0)):
        raise ValueError('Feedback map and native observations describe different crystals')
    source.ensure_asu()
    native.ensure_asu()
    flags = native.column_with_label('FreeR_flag').array
    free = {hkl for hkl, flag in zip(indices(native.array), flags) if flag == args.free_value}
    work = {hkl for hkl, flag in zip(indices(native.array), flags)
            if np.isfinite(flag) and flag != args.free_value}
    if not free or free & work:
        raise ValueError('Original reflection partition is missing or ambiguous')
    clean = np.array([hkl in work for hkl in indices(source.array)])
    for label in ('FWT', 'PHWT'):
        clean &= np.isfinite(source.column_with_label(label).array)
    if not clean.any():
        raise ValueError('No finite work-set map coefficients')
    removed = source.nreflections - int(clean.sum())
    source.set_data(np.ascontiguousarray(source.array[clean]))
    source.update_reso()
    if not free.isdisjoint(indices(source.array)):
        raise ValueError('Free reflections present in feedback output')
    source.write_to_file(str(args.output))
    args.output.with_suffix('.audit.json').write_text(json.dumps(dict(
        native_free=len(free), rows_kept=source.nreflections, rows_removed=removed,
        free_hkl_in_output=0), indent=2) + '\n')


if __name__ == '__main__':
    main()
