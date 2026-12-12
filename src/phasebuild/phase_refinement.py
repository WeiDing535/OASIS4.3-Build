import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time
import xml.etree.ElementTree as ET
import gemmi
import numpy as np
from .data import fingerprint
from .refinement import reflection_partition, verify_free_flags
def merge_experimental_phases(native_path, phase_path, output, representation='hl', free_value=0, phase_prefix='SAD_'):
    if phase_prefix not in ('SAD_','DM_'):raise ValueError('Invalid phase prefix')
    if representation not in ['hl', 'phifom']:
        raise ValueError('Phase representation must be hl or phifom')
    native, partition = reflection_partition(native_path, free_value=free_value)
    phases = gemmi.read_mtz_file(str(phase_path))
    if (native.spacegroup.hm != phases.spacegroup.hm or
            not np.allclose(native.cell.parameters, phases.cell.parameters, rtol=0., atol=.01)):
        raise ValueError('Native and experimental phase crystal settings differ')
    labels = ['HLA', 'HLB', 'HLC', 'HLD'] if representation == 'hl' else ['PHIB', 'FOM']
    types = ['A'] * 4 if representation == 'hl' else ['P', 'W']
    for label, kind in zip(labels, types):
        if phases.column_labels().count(label) != 1 or phases.column_with_label(label).type != kind:
            raise ValueError('Required unique experimental phase column/type: ' + label)
    original = np.array(native, copy=True)
    source = np.array(phases, copy=False)
    if not np.all(source[:, :3] == np.rint(source[:, :3])):
        raise ValueError('Noninteger experimental HKLs')
    lookup = {tuple(row[:3].astype(int)): row for row in source}
    if len(lookup) != len(source):
        raise ValueError('Duplicate experimental HKLs')
    keys = [tuple(row[:3].astype(int)) for row in original]
    if len(set(keys)) != len(keys):
        raise ValueError('Duplicate native HKLs')
    priors = np.full((len(original), len(labels)), np.nan, dtype=np.float32)
    columns = [phases.column_labels().index(label) for label in labels]
    matched = 0
    for i, key in enumerate(keys):
        row = lookup.get(key)
        if row is None:
            continue
        values = row[columns]
        if not np.isfinite(values).all():
            continue
        if representation == 'phifom' and not 0. <= values[1] <= 1.:
            raise ValueError('Experimental FOM outside [0,1]')
        if phase_prefix=='DM_' and original[i,native.column_labels().index('FreeR_flag')]==free_value:continue
        priors[i] = values
        matched += 1
    if not matched:
        raise ValueError('No exact-HKL finite experimental phases matched native data')
    dataset = native.add_dataset('density_modified_work_phase_restraint' if phase_prefix=='DM_' else 'original_experimental_phase_prior')
    destination_labels = [phase_prefix + label for label in labels]
    if any(label in native.column_labels() for label in destination_labels):
        raise ValueError('Native already has requested SAD prior columns')
    for label, kind in zip(destination_labels, types):
        native.add_column(label, kind, dataset.id)
    native.set_data(np.column_stack([original, priors]))
    native.update_reso()
    output = Path(output)
    if output.exists():
        raise ValueError('Merged MTZ output already exists')
    native.write_to_file(str(output))
    restored = np.array(gemmi.read_mtz_file(str(output)), copy=False)
    if not np.array_equal(restored[:, :original.shape[1]], original, equal_nan=True):
        raise RuntimeError('Native input columns changed during phase join')
    flags = original[:, native.column_labels().index('FreeR_flag')]
    missing = ~np.isfinite(priors).all(axis=1)
    distances = native.make_d_array()
    report = {'native': fingerprint(native_path), 'phase_source': fingerprint(phase_path),
        'output': fingerprint(output), 'representation': representation,
        'source_labels': labels, 'destination_labels': destination_labels, 'phase_source_kind':'density_modified_work' if phase_prefix=='DM_' else 'original_sad',
        'native_partition': partition, 'native_rows': len(original),
        'matched_prior_rows': matched, 'missing_prior_rows': int(missing.sum()),
        'matched_free_prior_rows': int(np.sum((flags == free_value) & ~missing)),
        'matched_work_prior_rows': int(np.sum((flags != free_value) & ~missing)),
        'source_rows_not_in_native': len(set(lookup) - set(keys)),
        'prior_resolution_high': float(distances[~missing].min()),
        'missing_prior_resolution_high': float(distances[missing].min()) if missing.any() else None,
        'native_columns_bitwise_unchanged': True, 'native_row_order_unchanged': True,
        'native_column_labels': gemmi.read_mtz_file(str(native_path)).column_labels(),
        'missing_values_policy': 'NaN; never replaced by zero, model phases, extrapolation or nearest HKL',
        'matching': 'Exact integer HKL; same space-group setting and unit cell; no reindexing or symmetry expansion'}
    output.with_suffix('.audit.json').write_text(json.dumps(report, indent=2) + '\n')
    return report
