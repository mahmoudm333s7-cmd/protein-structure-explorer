"""Which residues touch which, measured by atom-to-atom distance."""

from Bio.PDB import NeighborSearch

from .structure import is_amino_acid


def residue_label(residue):
    """A short readable name such as 'A:ILE33'."""
    return f"{residue.get_parent().id}:{residue.get_resname()}{residue.id[1]}"


def bonded_neighbours(residue_a, residue_b):
    """True for two residues next to each other in the same chain.

    Those are joined by a peptide bond, so their atoms are always close. They
    are chemistry, not a contact, and counting them hides the interesting
    pairs.
    """
    same_chain = residue_a.get_parent().id == residue_b.get_parent().id
    return same_chain and abs(residue_a.id[1] - residue_b.id[1]) == 1


def residue_contacts(structure, cutoff=4.0, include_hetero=False, include_bonded=False):
    """Return residue pairs closer than `cutoff` angstroms.

    Each entry is a dict with the two residues, their closest atom distance and
    the number of atom pairs inside the cutoff. Pairs inside one residue are
    skipped: they are not contacts, they are the residue itself. Residues
    joined by a peptide bond are skipped too unless `include_bonded` is set.
    """
    model = next(structure.get_models())
    atoms = [atom for atom in model.get_atoms() if atom.element != "H"]
    if not include_hetero:
        atoms = [atom for atom in atoms if is_amino_acid(atom.get_parent())]

    search = NeighborSearch(atoms)
    pairs = {}
    for atom_a, atom_b in search.search_all(cutoff, level="A"):
        residue_a = atom_a.get_parent()
        residue_b = atom_b.get_parent()
        if residue_a is residue_b:
            continue
        if not include_bonded and bonded_neighbours(residue_a, residue_b):
            continue
        if not include_hetero and not (is_amino_acid(residue_a) and is_amino_acid(residue_b)):
            continue
        key = tuple(sorted([residue_label(residue_a), residue_label(residue_b)]))
        distance = atom_a - atom_b
        entry = pairs.get(key)
        if entry is None:
            pairs[key] = {"pair": key, "min_distance": distance, "atom_pairs": 1}
        else:
            entry["min_distance"] = min(entry["min_distance"], distance)
            entry["atom_pairs"] += 1

    return sorted(pairs.values(), key=lambda entry: entry["min_distance"])


def contacts_per_residue(contacts):
    """How many distinct partners each residue has, most connected first."""
    counts = {}
    for contact in contacts:
        for label in contact["pair"]:
            counts[label] = counts.get(label, 0) + 1
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))


def write_contacts_tsv(contacts, path):
    with open(path, "w") as handle:
        handle.write("residue_1\tresidue_2\tmin_distance_A\tatom_pairs\n")
        for contact in contacts:
            handle.write(
                f"{contact['pair'][0]}\t{contact['pair'][1]}\t"
                f"{contact['min_distance']:.2f}\t{contact['atom_pairs']}\n"
            )
    return path
