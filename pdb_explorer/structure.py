"""Load a structure file and describe it in plain numbers."""

import os
import urllib.request

from Bio.PDB import MMCIFParser, PDBParser

AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}


def load_structure(path, structure_id=None):
    """Read a .pdb or .mmcif file. Waters and ligands stay in as hetero residues."""
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    structure_id = structure_id or os.path.basename(path).split(".")[0].upper()
    if path.lower().endswith((".cif", ".mmcif")):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    return parser.get_structure(structure_id, path)


def download_structure(pdb_id, target_dir="."):
    """Fetch a structure file from RCSB and return the local path."""
    pdb_id = pdb_id.strip().lower()
    os.makedirs(target_dir, exist_ok=True)
    path = os.path.join(target_dir, f"{pdb_id}.pdb")
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    with urllib.request.urlopen(url, timeout=60) as response, open(path, "wb") as handle:
        handle.write(response.read())
    return path


def is_amino_acid(residue):
    return residue.id[0] == " " and residue.get_resname().strip() in AMINO_ACIDS


def protein_residues(structure):
    """Every standard amino acid residue in the structure, in file order."""
    return [residue for residue in structure.get_residues() if is_amino_acid(residue)]


def summary(structure):
    """Chain names, residue counts, resolution and other headline numbers."""
    header = structure.header or {}
    model = next(structure.get_models())
    chains = []
    for chain in model:
        residues = list(chain)
        protein = [residue for residue in residues if is_amino_acid(residue)]
        hetero = [residue for residue in residues if residue.id[0] != " "]
        chains.append(
            {
                "id": chain.id,
                "protein_residues": len(protein),
                "hetero_residues": len(hetero),
                "atoms": sum(1 for _ in chain.get_atoms()),
            }
        )
    resolution = header.get("resolution")
    return {
        "id": structure.id,
        "title": (header.get("head") or header.get("name") or "").strip(),
        "method": header.get("structure_method"),
        "resolution": float(resolution) if resolution else None,
        "models": len(structure),
        "chains": chains,
        "atoms": sum(1 for _ in structure.get_atoms()),
        "protein_residues": sum(chain["protein_residues"] for chain in chains),
    }
