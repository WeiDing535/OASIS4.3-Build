"""OASIS-Refine adapter with a fixed final cycle and free-set audit."""
from importlib.util import find_spec
from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
import time
import gemmi
import numpy as np
from . import __version__
from .data import fingerprint
from .refinement import reflection_partition, verify_free_flags

DEFAULT_ROOTS = ()


def locate(root=None):
    """Return a deployment root containing the minirefmac package."""
    if root:
        path = Path(root).expanduser().resolve()
        if (path / 'minirefmac' / 'cli.py').is_file():
            return str(path)
        raise ValueError('Configured minirefmac root lacks minirefmac/cli.py: ' + str(path))
    spec = find_spec('minirefmac')
    if spec is not None and spec.origin:
        return str(Path(spec.origin).resolve().parent.parent)
    for base in DEFAULT_ROOTS:
        if (Path(base) / 'minirefmac' / 'cli.py').is_file():
            return base
    raise ValueError('Install OASIS-Refine in the OASIS Python environment or set --minirefmac-root to its deployment root')


def _statistics(report, partition):
    cycles = []
    for row in report.get('cycles', ()):
        angle = row.get('rmsd_angle_deg')
        if angle is None and row.get('rmsd_angle') is not None:
            angle = float(np.degrees(row['rmsd_angle']))
        cycles.append({'cycle': int(round(row.get('cycle', 0))),
                       'r_work': float(row.get('r_work', float('nan'))),
                       'r_free': float(row.get('r_free', float('nan'))),
                       'bond_rmsd_angstrom': row.get('rmsd_bond'),
                       'angle_rmsd_degrees': angle})
    if not cycles:
        raise RuntimeError('minirefmac produced no refinement cycles')
    used_total = int(report.get('n_ref', partition['usable_observations']))
    used_free = int(partition['usable_free'])
    return {'initial': cycles[0], 'final': cycles[-1], 'cycles': cycles,
            'reflections_used_total': used_total,
            'reflections_used_free': used_free,
            'reflections_used_work': used_total - used_free,
            'resolution_low': float(report.get('d_max', partition['observed_resolution_low'])),
            'resolution_high': float(report.get('d_min', partition['observed_resolution_high']))}


def _hl_quartet(mtz_path, destination):
    """Derive approximate combined phase coefficients from PHWT and FOM."""
    m = gemmi.read_mtz_file(str(mtz_path))
    labels = m.column_labels()
    if 'PHCOMB' in labels and 'HLACOMB' in labels:
        return False
    if 'PHWT' not in labels:
        raise ValueError('refined MTZ lacks PHWT; the combined phase quartet '
                         'cannot be derived')
    data = np.array(m, copy=True)
    phase = np.deg2rad(data[:, labels.index('PHWT')])
    fom = data[:, labels.index('FOM')] if 'FOM' in labels else np.ones(len(data))
    kappa = np.clip(np.abs(fom) * 81.0, 0.0, 81.0)
    hla = kappa * np.cos(phase)
    hlb = kappa * np.sin(phase)
    hlc = np.zeros(len(data))
    hld = np.zeros(len(data))
    out = gemmi.Mtz(with_base=True)
    out.spacegroup = m.spacegroup
    out.set_cell_for_all(m.cell)
    for dataset in m.datasets:
        if dataset.id:
            out.add_dataset(dataset.project_name or 'data')
            break
    else:
        out.add_dataset('data')
    for column in m.columns:
        if column.label in ('H', 'K', 'L'):
            continue
        out.add_column(column.label, column.type)
    out.add_column('PHCOMB', 'P')
    for name in ('HLACOMB', 'HLBCOMB', 'HLCCOMB', 'HLDCOMB'):
        out.add_column(name, 'A')
    comb = np.degrees(np.arctan2(hlb, hla)) % 360.0
    comb = np.where(np.isfinite(comb), comb, 0.0)
    out.set_data(np.column_stack([data[:, :3], data[:, 3:], comb,
                                  hla, hlb, hlc, hld]).astype(np.float32))
    out.write_to_file(str(destination))
    return True


def refine(mtz_path, model_path, output, cycles=10, root=None, fp='F', sigfp='SIGF',
           free='FreeR_flag', free_value=0, timeout=3600, ncyc_maxiter=10,
           phase_prior=False, phase_prior_mtz=None, b_scale=None, *,
           weight_scale=None):
    """Refine ``model_path`` against ``mtz_path`` with minirefmac.

    The original free set is preserved and audited.
    Selection is the fixed final cycle; Rfree is never read for selection.

    ``phase_prior_mtz`` supplies a PHIB/FOM (or HLA..D) phase source that is
    merged with the observations. The phases are refined with this prior.
    """
    if not isinstance(cycles, int) or cycles < 0:
        raise ValueError('Refinement cycles must be a nonnegative integer')
    root = locate(root)
    mtz, partition = reflection_partition(mtz_path, fp, sigfp, free, free_value)
    structure = gemmi.read_structure(str(model_path))
    if len(structure) != 1 or not structure[0]:
        chains = len(structure[0]) if len(structure) else 0
        residues = sum(1 for chain in structure[0] for _ in chain) if len(structure) else 0
        raise ValueError('Exactly one populated model required; the input model has '
                         '%d model(s), %d chain(s), %d residue(s)' % (len(structure), chains, residues))
    sg = structure.find_spacegroup()
    if sg is None or sg.number != mtz.spacegroup.number or not np.allclose(
            structure.cell.parameters, mtz.cell.parameters, rtol=0., atol=.01):
        raise ValueError('Model/data crystal cell or space group differs')
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    structure.write_pdb(str(out / 'input.pdb'))
    work = out / 'work'
    work.mkdir()
    tag = out.name
    # Prefer the interpreter running this pipeline: it already carries the
    # pinned gemmi/numpy/scipy stack that minirefmac needs.
    interpreter = os.environ.get('PHASEBUILD_PYTHON') or sys.executable or 'python3'
    engine_mtz = Path(mtz_path).resolve()
    phase_audit = None
    if phase_prior_mtz:
        from .phase_refinement import merge_experimental_phases
        merged = out / 'phase_prior_merged.mtz'
        phase_audit = merge_experimental_phases(str(engine_mtz), str(phase_prior_mtz),
                                                 merged, 'phifom', free_value=free_value,
                                                 phase_prefix='DM_')
        engine_mtz = merged
        phase_prior = True
    command = [interpreter, '-m', 'minirefmac.cli',
               '--mtz', str(engine_mtz), '--pdb', str(out / 'input.pdb'),
               '--out-dir', str(work), '--tag', tag,
               '--fp', fp, '--sigfp', sigfp, '--free', free,
               '--free-value', str(int(free_value)),
               '--ncyc', str(int(cycles)), '--maxiter', str(int(ncyc_maxiter)),
               '--early-stop', 'off', '--no-keep-best', '--weight-mode', 'fixed',
               '--quiet']
    if b_scale is not None:
        command.extend(['--b-scale', str(b_scale)])
    if weight_scale is not None:
        command.extend(['--weight-scale', str(weight_scale)])
    if phase_prior:
        command.append('--phase-prior')
    env = dict(os.environ)
    env['PYTHONPATH'] = root + (os.pathsep + env['PYTHONPATH'] if env.get('PYTHONPATH') else '')
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
               VECLIB_MAXIMUM_THREADS='1')
    keywords = {'engine': 'minirefmac', 'ncyc': int(cycles), 'maxiter': int(ncyc_maxiter),
                'fp': fp, 'sigfp': sigfp, 'free': free, 'free_value': int(free_value),
                'early_stop': 'off', 'keep_best': False, 'weight_mode': 'fixed'}
    if b_scale is not None:
        keywords['b_scale'] = float(b_scale)
    if weight_scale is not None:
        keywords['weight_scale'] = float(weight_scale)
    report = {'version': __version__, 'engine': 'in-house-minirefmac',
              'model_input': fingerprint(model_path), 'reflections': partition,
              'root': root, 'command': command, 'keywords': keywords,
              'requested_cycles': cycles,
              'selection': 'Fixed final cycle and initial work-set weight; Rfree only reported.',
              'scope': 'Native amplitudes, original free flags, no target reference or phase restraints. '
                       'In-house ML refinement with bundled monomer restraints. '
                       'These values are not a certified independent blind-test Rfree.'}
    if phase_prior:
        # The prior is always recorded, including the case where it is read
        # from the input MTZ's own PHIB/FOM columns instead of a separate
        # prior file.
        report['phase_prior'] = {
            'mode': 'mlhl_prior',
            'source': (fingerprint(phase_prior_mtz) if phase_prior_mtz
                       else {'path': str(Path(mtz_path).resolve()),
                             'columns': 'PHIB/FOM read from the input MTZ'}),
            'audit': phase_audit,
            'approximation': True,
            'equivalent_to_fixed_phase_restraint': False,
            'note': 'The engine refines the phases with the supplied prior.'}
    started = time.perf_counter()
    try:
        with (out / 'refine.log').open('w') as log:
            result = subprocess.run(command, text=True, stdout=log, stderr=subprocess.STDOUT,
                                    cwd=str(out), env=env, timeout=timeout)
        report['returncode'] = result.returncode
        raw_mtz = work / (tag + '_refined.mtz')
        raw_pdb = work / (tag + '_refined.pdb')
        raw_json = work / (tag + '_report.json')
        if result.returncode != 0 or not raw_mtz.is_file() or not raw_pdb.is_file():
            raise RuntimeError('minirefmac failed; see ' + str(out / 'refine.log'))
        engine_report = json.loads(raw_json.read_text()) if raw_json.is_file() else {}
        shutil.copyfile(raw_pdb, out / 'refined.pdb')
        shutil.copyfile(raw_mtz, out / 'refined.mtz')

        quartet = _hl_quartet(out / 'refined.mtz', out / 'refined.mtz')
        stats = _statistics(engine_report, partition)
        if stats['final']['cycle'] != cycles:
            raise RuntimeError('minirefmac did not complete the requested cycle count')
        written = engine_report.get('written') or {}
        if written.get('cycle', cycles) != cycles or engine_report.get('early_stopped'):
            raise RuntimeError('minirefmac did not write the requested final cycle')
        output_mtz = gemmi.read_mtz_file(str(out / 'refined.mtz'))
        flag_audit = verify_free_flags(mtz, output_mtz, free, fp, sigfp)
        refined = gemmi.read_structure(str(out / 'refined.pdb'))
        refined.make_mmcif_document().write_file(str(out / 'model.cif'))
        report.update(status='success', statistics=stats, free_flags_preserved=True,
                      free_flag_audit=flag_audit,
                      combined_phase_quartet={
                          'derived': bool(quartet),
                          'columns': ['PHCOMB', 'HLACOMB', 'HLBCOMB', 'HLCCOMB', 'HLDCOMB'],
                          'source': 'PHWT and FOM of the refined map',
                          'approximation': True,
                          'note': 'Approximate phase coefficients derived from the refined phase and figure of merit.'},
                      output_model=fingerprint(out / 'model.cif'),
                      output_mtz=fingerprint(out / 'refined.mtz'))
    except Exception as error:
        report.update(status='failed', error=str(error))
        raise
    finally:
        report['seconds'] = time.perf_counter() - started
        (out / 'refinement_report.json').write_text(
            json.dumps(report, indent=2, allow_nan=False) + '\n')
    return report
