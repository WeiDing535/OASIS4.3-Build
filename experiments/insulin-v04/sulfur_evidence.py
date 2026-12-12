"""Score cysteine geometry against unlabeled anomalous sulfur positions."""
import argparse
import json
from pathlib import Path

import gemmi
import numpy as np

from phasebuild.chemistry import rotatable_bonds
from phasebuild.data import Density, fingerprint
from phasebuild.model import read_backbone
from phasebuild.profile import frames
from phasebuild.rotamers import load_library
from phasebuild.sidechains import rotate_chis


def sulfur_distances(chain, density, entry, sites):
    component = entry['component']
    names = ['N', 'CA', 'C', 'O', *component['sidechain_names']]
    index = names.index('SG')
    rotors = rotatable_bonds(component)
    angles = np.linspace(-np.pi, np.pi, 36, endpoint=False)
    distances = np.empty((len(chain), len(sites)))
    for row, backbone in enumerate(chain):
        center, axes = frames(backbone)
        trial = np.asarray(entry['conformers'][0]) @ axes.T + center
        trial[:4] = backbone
        samples = [rotate_chis(trial, rotors, names, [theta])[index] for theta in angles]
        distances[row] = [min(density.distance(sample, site) for sample in samples) for site in sites]
    return distances


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ('map', 'model', 'sites', 'rotamers', 'output'):
        parser.add_argument('--' + field, required=True, type=Path)
    args = parser.parse_args()
    density = Density(args.map)
    structure = gemmi.read_structure(str(args.sites))
    structure.setup_cell_images()
    sites = [list(atom.pos) for chain in structure[0] for residue in chain
             for atom in residue if atom.element.name == 'S']
    if not sites or structure.find_spacegroup().number != density.sg.number or not np.allclose(
            structure.cell.parameters, density.cell.parameters, atol=.01, rtol=0):
        raise ValueError('Sulfur sites and density map must share a crystal')
    chains = read_backbone(args.model, density)
    density.cell = structure.cell
    entry = load_library(args.rotamers)['entries']['CYS']
    result = [sulfur_distances(chain, density, entry, sites).tolist() for chain in chains]
    args.output.write_text(json.dumps(dict(sites=fingerprint(args.sites), model=fingerprint(args.model),
                                          distances=result), indent=2) + '\n')


if __name__ == '__main__':
    main()
