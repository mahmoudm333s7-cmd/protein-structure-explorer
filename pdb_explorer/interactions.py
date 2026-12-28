"""Conservative geometric screening for possible salt-bridge contacts.

Only charged Arg/Lys and Asp/Glu side-chain atoms are considered. The output
is a distance-based candidate list, not a claim that a salt bridge is
chemically present: protonation, solvent, geometry and experimental quality
are not modeled.
"""
import math
from Bio.PDB import NeighborSearch

POSITIVE_ATOMS = {
    "ARG": frozenset({"NE", "NH1", "NH2"}),
    "LYS": frozenset({"NZ"}),
}
NEGATIVE_ATOMS = {
    "ASP": frozenset({"OD1", "OD2"}),
    "GLU": frozenset({"OE1", "OE2"}),
}

def _charge_class(residue, atom):
    name = residue.get_resname().upper()
    atom_name = atom.get_name().strip()
    if atom_name in POSITIVE_ATOMS.get(name, ()):
        return 1
    if atom_name in NEGATIVE_ATOMS.get(name, ()):
        return -1
    return 0

def _residue_label(residue):
    chain = residue.get_parent().id
    number = residue.id[1]
    insertion = residue.id[2].strip()
    return f"{chain}:{residue.get_resname()}{number}{insertion}"

def salt_bridge_candidates(structure, cutoff=4.0):
    """Return oppositely charged side-chain atom contacts within cutoff Å."""
    if not isinstance(cutoff, (int, float)) or not math.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("salt-bridge cutoff must be a finite positive number")
    model = next(structure.get_models())
    atoms = [
        atom for atom in model.get_atoms()
        if atom.element.upper() in {"N", "O"}
        and _charge_class(atom.get_parent(), atom) != 0
    ]
    search = NeighborSearch(atoms)
    candidates = {}
    for atom_a, atom_b in search.search_all(float(cutoff), level="A"):
        residue_a, residue_b = atom_a.get_parent(), atom_b.get_parent()
        if residue_a is residue_b:
            continue
        charge_a = _charge_class(residue_a, atom_a)
        charge_b = _charge_class(residue_b, atom_b)
        if charge_a * charge_b != -1:
            continue
        label_a, label_b = _residue_label(residue_a), _residue_label(residue_b)
        key = tuple(sorted((label_a, label_b)))
        distance = float(atom_a - atom_b)
        entry = candidates.get(key)
        atom_pair = tuple(sorted((f"{label_a}:{atom_a.get_name().strip()}",
                                  f"{label_b}:{atom_b.get_name().strip()}")))
        if entry is None:
            candidates[key] = {
                "residue_1": key[0], "residue_2": key[1],
                "min_distance": distance, "atom_pairs": 1,
                "closest_atoms": atom_pair,
            }
        else:
            entry["atom_pairs"] += 1
            if distance < entry["min_distance"]:
                entry["min_distance"] = distance
                entry["closest_atoms"] = atom_pair
    return sorted(candidates.values(), key=lambda row: row["min_distance"])

def write_salt_bridges_tsv(candidates, path):
    with open(path, "w") as handle:
        handle.write("residue_1\tresidue_2\tmin_distance_A\tatom_pairs\tclosest_atoms\n")
        for row in candidates:
            handle.write(
                f"{row['residue_1']}\t{row['residue_2']}\t"
                f"{row['min_distance']:.3f}\t{row['atom_pairs']}\t"
                f"{' - '.join(row['closest_atoms'])}\n"
            )
    return path
