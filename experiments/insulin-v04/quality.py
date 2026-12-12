import numpy as np

def assess(structure, density, support):
    out = []
    for chain in structure[0]:
        for res in chain:
            atoms = [a for a in res if a.element.atomic_number > 1]
            weak = []
            if atoms:
                xyz = np.array([list(a.pos) for a in atoms], dtype=float)
                d = np.asarray(density.sample(xyz)).ravel()
                s = np.asarray(support.sample(xyz)).ravel()
                weak = [a.name for a, dv, sv in zip(atoms, d, s)
                        if dv < 0.5 and sv < 0.5]
            out.append({"chain": chain.name,
                        "number": res.seqid.num,
                        "weak_atoms": weak})
    return out
