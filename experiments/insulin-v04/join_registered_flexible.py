"""Close adjacent sequence-registered fragments with a bounded peptide repair."""
import argparse
import json
from pathlib import Path

import gemmi
import numpy as np
from scipy.optimize import least_squares

from phasebuild.data import Density, fingerprint
from phasebuild.geometry import oxygen
from phasebuild.loops import sequence_bindings, transformed_images
from phasebuild.model import read_backbone
from phasebuild.sequencing import annotate_structure, read_sequences
from phasebuild.trace import write_backbone
from phasebuild.validation import angle, peptide_metrics, peptide_valid


def repair_peptide(left, right, density):
    a = left[-1].copy()
    b = right[0].copy()
    original_n = b[0].copy()

    def carbonyl(n):
        psi = np.rad2deg(gemmi.calculate_dihedral(*[gemmi.Position(*p) for p in [*a[:3], n]]))
        return oxygen(*a[:3], psi)

    def residual(params):
        n = params[:3]
        shift = params[3:]
        b[:] = right[0] + shift
        b[0] = n
        geom = peptide_metrics(a, b)
        return np.r_[(geom['c_n'] - 1.33) / .06,
                     (np.linalg.norm(n - b[1]) - 1.458) / .06,
                     (geom['ca_c_n'] - 116.2) / 10.,
                     (geom['c_n_ca'] - 121.7) / 10.,
                     (angle(n, b[1], b[2]) - 111.) / 10.,
                     geom['omega_trans_deviation'] / 20.,
                     (n - original_n) / .4, shift / .25,
                     max(0., 1. - float(density.sample(carbonyl(n))))]

    fit = least_squares(residual, np.r_[original_n, np.zeros(3)], max_nfev=60)
    shift = fit.x[3:]
    right = right + shift
    b = right[0].copy()
    b[0] = fit.x[:3]
    move = float(np.linalg.norm(b[0] - original_n))
    metrics = peptide_metrics(a, b)
    if np.linalg.norm(shift) > .40 or move > .65 or not peptide_valid(metrics) or abs(np.linalg.norm(b[0] - b[1]) - 1.458) > .12:
        return None
    a[3] = carbonyl(b[0])
    if min(density.sample(np.array([a[3], b[0]]))) < .5:
        return None
    return np.concatenate([left[:-1], [a, b], right[1:]]), metrics, move


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ('map', 'model', 'sequence', 'assignment', 'output'):
        parser.add_argument('--' + field, required=True, type=Path)
    args = parser.parse_args()
    report = json.loads(args.assignment.read_text())
    seq_input = fingerprint(args.sequence)
    if seq_input['sha256'] != report['sequence_input']['sha256']:
        raise ValueError('Sequence differs from assignment')
    density = Density(args.map)
    structure = gemmi.read_structure(str(args.model))
    records = read_sequences(args.sequence)
    chains = read_backbone(args.model, density)
    bindings = sequence_bindings(structure, report['sequence_assignment'], records)
    accepted = []
    while True:
        candidates = []
        for i, a in enumerate(bindings):
            if a is None:
                continue
            for j, b in enumerate(bindings):
                if b is None or a['record'] != b['record'] or a['end'] != b['start']:
                    continue
                for _, image, operator in transformed_images(chains[j], chains[i][-1, 1], density, 4.2):
                    result = repair_peptide(chains[i], image, density)
                    if result is not None and np.mean(density.score(result[0])) >= (
                            np.mean(density.score(np.concatenate([chains[i], image]))) - .2):
                        merged, metrics, move = result
                        candidates.append((move, i, j, merged, metrics, operator))
        if not candidates:
            break
        move, i, j, merged, metrics, operator = min(candidates, key=lambda item: item[0])
        binding = dict(bindings[i], end=bindings[j]['end'])
        accepted.append(dict(binding=binding, n_displacement=move, geometry=metrics, operator=operator))
        chains = [c for k, c in enumerate(chains) if k not in (i, j)] + [merged]
        bindings = [b for k, b in enumerate(bindings) if k not in (i, j)] + [binding]
    decisions = []
    for i, (chain, binding) in enumerate(zip(chains, bindings)):
        row = dict(fragment_index=i, length=len(chain), accepted=binding is not None)
        if binding is not None:
            row.update(sequence_record=binding['record'], start=binding['start']+1, end=binding['end'])
        decisions.append(row)
    args.output.mkdir()
    write_backbone(args.output / 'backbone.cif', chains, density)
    assignment = dict(decisions=decisions, assigned_residues=sum(d['length'] for d in decisions if d['accepted']))
    annotate_structure(args.output / 'backbone.cif', args.output / 'model.cif', assignment, records)
    (args.output / 'build_report.json').write_text(json.dumps(dict(
        sequence_input=seq_input, sequence_assignment=assignment, joins=accepted,
        map=fingerprint(args.map), source_assignment=fingerprint(args.assignment)), indent=2) + '\n')


if __name__ == '__main__':
    main()
